# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""The kernels of a device have to compute what those of the host do.

They do so in other ways: a device takes the four faces of a cell in one kernel, and the
volume term in the one of the predictor; it keeps to temporaries that are written once, and
splits a kernel into several where they need more memory than a block of its threads shares.
So the expressions of its kernels are evaluated here as they stand, with random operands,
against those of the host that do the same work.
"""

import functools

import numpy as np
import pytest
from kernel_values import (
    CONFIGURATIONS,
    generated_kernels,
    random_value,
    run,
    tensors_of,
)
from kernels import plasticity
from kernels.aderdg.aderdg import MAX_SUBSTEPS, SUBSTEPS_OF_KERNELS
from kernels.faceoutputs import KINDS

# how the kernel of the four faces of a cell names the operands of one of them
OF_FACE = {
    "faceTrace": "faceTraces",
    "faceTraceNeighbor": "faceTracesNeighbor",
    "AplusT": "faceAplusT",
    "T": "faceT",
    "fluxCoefficients": "faceFluxCoefficients",
    "faceNormal": "faceNormals",
    "interfaceFlux": "faceInterfaceFlux",
    "interfaceSkin": "faceInterfaceSkin",
}

# the predictors of the host with the kernel of the device that stands for each, or the first
# of a chain of them; one that is a family writes the time derivatives, or keeps them
CHAIN = [f"gpu_predictor{part}" for part in ("Start", "Operator", "System", "Finish")]
PREDICTORS = {
    "derivative": ["gpu_derivative"],
    "_derivative_0": ["_gpu_derivative_0"],
    "_derivative_1": ["_gpu_derivative_1"],
    "spaceTimePredictor": ["gpu_spaceTimePredictor", CHAIN[0]],
}

# solids of all equations, whose plastic strain follows from other constants with a material
# that varies in the cell
SOLIDS = (
    "elastic",
    "anisotropic",
    "anisotropic-nodal",
    "poroelastic",
    "viscoelastic",
    "viscoelastic-nodal",
    "viscoelastic-fused",
    "viscoelastic-fused-nodal",
)
# the configurations with a kernel of the device that corrects a cell and predicts its next step
# along, with the two members of the predictor (LinearCK.joinsSteps)
JOINING = ["elastic", "anisotropic", "acoustic", "acoustic-high"]
# those that leave a gap behind what a cell writes where a kernel may write over it
# (LinearCK.padsOutputs)
PADDING = JOINING


@pytest.fixture(scope="module", params=["dubiner", "bernstein"])
def kernels(request, tmp_path_factory):
    """The kernels of each configuration by their names. The Bernstein basis takes ways of its
    own on a device (ADERDGBase.factorsLift)."""
    return generated_kernels(
        tmp_path_factory.mktemp("kernels"),
        basis=request.param,
        features=("condition_bits",),
    )


def tensors(statements):
    return functools.reduce(lambda x, y: x | y, map(tensors_of, statements))


def of_face(name, face):
    """The name of an operand of one face in the kernel of the four."""
    base, _, member = name.partition("(")
    if base not in OF_FACE:
        return name
    index = f"{face},{member}" if member else f"{face})"
    return f"{OF_FACE[base]}({index}"


def results(statements, values):
    """What the kernels write but for their temporaries."""
    temporary = {name for name, x in tensors(statements).items() if x.temporary}
    written = run(statements, values)
    return {name: value for name, value in written.items() if name not in temporary}


def predict_in_steps(kernels, order, values):
    """What a predictor writes that is a chain of kernels, run as the C++ code does
    (DevicePredictor in src/WavePropagation/Solver/STP/Time.h)."""
    written = {}

    def execute(name, **given):
        written.update(results(kernels[f"::{name}"], values | written | given))

    start, operator, system, finish = CHAIN
    execute(start)
    for _ in range(order - 1):
        for level in range(order):
            predictor = written["spaceTimePredictor"].copy()
            execute(
                operator,
                predictorLevel=predictor[..., level],
                timeBasisAtStart=values["wHat"][level],
            )
            predictor[..., level] = written.pop("predictorLevel")
            written["spaceTimePredictor"] = predictor
        execute(system)
    execute(finish)
    return written


def values_of(*kernels, **given):
    """A value for every operand of the kernels, random but for those given."""
    operands = functools.reduce(lambda x, y: x | y, map(tensors, kernels))
    return {name: random_value(name, tensor) for name, tensor in operands.items()} | {
        name: value for name, value in given.items() if name in operands
    }


def assert_same(device, host):
    assert device.keys() == host.keys()
    for name, value in host.items():
        assert np.abs(device[name] - value).max() <= 1e-10 * np.abs(value).max(), name


@pytest.mark.parametrize("configuration", CONFIGURATIONS)
def test_every_kernel_has_a_test(kernels, configuration):
    """Which kernels of the device have none of the host under the same name, and what the
    tests below hold against each other instead."""
    names = {name.split("::")[-1] for name in kernels[configuration]}
    device = {name for name in names if "gpu_" in name}
    alone = {name for name in device if name.replace("gpu_", "") not in names}
    inSteps = configuration.startswith("poroelastic-")
    # (the integral of the output adds what it reads, and the host does so without a kernel; the
    # trace of a surface with gravity takes the place of two kernels, see test_surface_trace.py)
    alone -= {
        "gpu_faceTraces",
        "gpu_faceCorrectors",
        "gpu_integrateDofs",
        "gpu_fsgTrace",
    }
    members = range(len(SUBSTEPS_OF_KERNELS))
    alone -= {f"_gpu_faceSubsteps_{face + 4 * k}" for face in range(4) for k in members}
    alone -= {f"_gpu_faceOutputs_{k}" for k in members}
    joined = {f"_gpu_joinedStep_{member}" for member in range(2)}
    assert (joined <= alone) == (configuration in JOINING)
    assert alone - joined == set(CHAIN if inSteps else [])
    assert ("gpu_spaceTimePredictor" in device) == (configuration == "poroelastic")


@pytest.mark.parametrize("configuration", CONFIGURATIONS)
def test_a_kernel_computes_what_that_of_the_host_does(kernels, configuration):
    compared = 0
    for name, device in kernels[configuration].items():
        nameOfHost = name.replace("gpu_", "")
        host = kernels[configuration].get(nameOfHost)
        if (
            "gpu_" not in name
            or host is None
            or nameOfHost.removeprefix("::") in PREDICTORS
        ):
            continue
        values = values_of(device, host)
        assert_same(results(device, values), results(host, values))
        compared += 1
    assert compared > 20


@pytest.fixture(scope="module")
def kernels_of_tensorforge(tmp_path_factory):
    """The kernels of the solids with TensorForge, which generates the plasticity as one,
    and so what a cell writes on its faces."""
    return generated_kernels(
        tmp_path_factory.mktemp("tensorforge"),
        names=SOLIDS,
        features=("staged_writes",),
    )


@pytest.mark.parametrize("configuration", SOLIDS)
def test_the_plasticity_in_one_kernel(kernels_of_tensorforge, configuration):
    of = kernels_of_tensorforge[configuration]
    device, host = of["::gpu_plasticity"], of["::plasticity"]
    huge = 1e10
    for given, checked, yielded in (
        ({"yieldMargin": huge}, 0, 0),
        ({"cohesionTimesCosAngularFriction": huge, "sinAngularFriction": 0}, 1, 0),
        ({}, 1, 1),
    ):
        values = values_of(device, host)
        for name, value in given.items():
            values[name] = np.full_like(values[name], value)
        expected = results(host, values)
        assert expected["checkedSteps"] - values["checkedSteps"] == checked
        assert expected["yieldedSteps"] - values["yieldedSteps"] == yielded
        assert_same(results(device, values), expected)


def test_the_plasticity_hands_over_what_it_releases(tmp_path, monkeypatch):
    """The kernel of the device may do something else with the change of the unknowns than to add
    it to them; here, it does just that."""
    correction = plasticity.wholeCorrection

    def added(aderdg, db, operands, *args, onDevice=False):
        stress, memory = operands[0], plasticity.memoryVariables(aderdg)

        def released(change, memoryChange, relax):
            yield relax(stress["kp"], stress["kp"] + change)
            if memory is not None:
                yield relax(memory["kpm"], memory["kpm"] + memoryChange)

        return correction(
            aderdg, db, operands, *args, onDevice, released if onDevice else None
        )

    monkeypatch.setattr(plasticity, "wholeCorrection", added)
    names = ("elastic", "viscoelastic", "viscoelastic-fused-nodal")
    kernels = generated_kernels(tmp_path, names=names, features=("staged_writes",))
    for name in names:
        device = kernels[name]["::gpu_plasticity"]
        host = kernels[name]["::plasticity"]
        values = values_of(device, host)
        assert_same(results(device, values), results(host, values))


@pytest.mark.parametrize("configuration", CONFIGURATIONS)
def test_the_predictor_applies_the_volume_term(kernels, configuration):
    """The predictor of a device, and the kernel of the volume term of the host after its
    predictor; in a cell that may be curved, the volume term comes later, from a kernel of its
    own (splitVolume)."""
    of = kernels[configuration]
    compared = 0
    for name, variants in PREDICTORS.items():
        for variant in variants:
            if f"::{variant}" not in of:
                continue
            inSteps = variant in CHAIN
            device = [
                statement
                for part in (CHAIN if inSteps else [variant])
                for statement in of[f"::{part}"]
            ]
            host = list(of[f"::{name}"])
            if not configuration.endswith("-curved"):
                host += of.get("::volumeExt") or of["::volume"]

            values = values_of(device, host)
            # the first derivative is the field, which the predictor of a device takes itself
            for first, field in (("dQ(0)", "Q"), ("dQane(0)", "Qane")):
                if first in values and field in values:
                    values[first] = values[field]
            # the stiff source term of a step: the host scales it beforehand
            for name in [name for name in values if name.startswith("G(")]:
                scale = values[f"Gt{name[1:]}"].reshape(values[name].shape)
                values[name] = values["timestep"] * scale
            # what the kernels sum up from nothing
            for field in ("Qext", "spaceTimePredictor"):
                if field in values:
                    values[field] = np.zeros_like(values[field])

            if inSteps:
                order = CONFIGURATIONS[configuration][2]
                found = predict_in_steps(of, order, values)
            else:
                found = results(device, values)
            expected = results(host, values)
            # what the host hands from the first of the two kernels to the second
            expected.pop("volumeFused", None)
            found.pop("dQ(0)", None)
            assert_same(found, expected)
            compared += 1
    assert compared > 0


@pytest.mark.parametrize("configuration", CONFIGURATIONS)
def test_the_faces_of_a_cell_in_one_kernel(kernels, configuration):
    of = kernels[configuration]

    traces = of["::gpu_faceTraces"]
    values = values_of(traces)
    found = results(traces, values)
    for face in range(4):
        host = of[f"::_faceTrace_{face}"]
        host = results(host, values_of(host))["faceTrace"]
        if "faceTracesBlock" in found:
            device = found["faceTracesBlock"][..., face]
        else:
            device = found[f"faceTraces({face})"]
        assert_same({"faceTrace": device}, {"faceTrace": host})

    correctors = of["::gpu_faceCorrectors"]
    values = values_of(correctors)
    ((target, device),) = results(correctors, values).items()
    for face in range(4):
        # one after the other into the same field
        host = of[f"::_faceCorrector_{face}"]
        operands = {
            name: values[of_face(name, face)]
            for name, tensor in tensors(host).items()
            if not tensor.temporary and tensor.values() is None
        }
        values[target] = results(host, values_of(host, **operands))[target]
    assert_same({target: device}, {target: values[target]})


@pytest.mark.parametrize("member", range(2))
@pytest.mark.parametrize("configuration", JOINING)
def test_a_joined_step_is_a_correction_and_a_prediction(kernels, configuration, member):
    """One kernel leaves what the correctors and then the predictor of the next step do."""
    of = kernels[configuration]
    correctors = of["::gpu_faceCorrectors"]
    predictor = of[f"::_gpu_derivative_{member}"]
    joined = of[f"::_gpu_joinedStep_{member}"]
    values = values_of(correctors, predictor, joined)
    corrected = results(correctors, values)
    assert corrected.keys() == {"Q"}
    assert np.abs(corrected["Q"] - values["Q"]).max() > 0
    assert_same(results(joined, values), results(predictor, values | corrected))


def substeps_of(of, derivatives):
    """The traces over the intervals of the scalars substepPower, from the traces of the time
    derivatives, as the host evaluates them one interval after the other."""
    integrate = of["::faceDerivativesAtTime"]
    found = []
    for substep in range(MAX_SUBSTEPS):
        values = values_of(integrate, **derivatives)
        for name in values:
            if name.startswith("power("):
                scalar = name.replace("power(", f"substepPower({substep},")
                values[name] = random_value(scalar, tensors(integrate)[name])
        found.append(results(integrate, values)["faceTraceNeighbor"])
    return found


@pytest.mark.parametrize("configuration", CONFIGURATIONS)
def test_the_integrals_over_the_steps_of_a_neighbour(kernels, configuration):
    """What a neighbour with a smaller time step reads: the traces of the time integral over
    each of its steps, for which a device has a kernel for the usual number of steps, and one for
    as many as there can be."""
    of = kernels[configuration]
    for face in range(4):
        derivatives = of[f"::_faceDerivatives_{face}"]
        derivatives = results(derivatives, values_of(derivatives))
        ofSteps = substeps_of(of, derivatives)
        for member, count in enumerate(SUBSTEPS_OF_KERNELS):
            device = of[f"::_gpu_faceSubsteps_{face + 4 * member}"]
            found = results(device, values_of(device))
            expected = {f"faceSubsteps({k})": ofSteps[k] for k in range(count)}
            assert_same(found, expected)


def test_gemmforge_writes_the_start_of_the_buffer_last(tmp_path):
    """The integrals over the steps of a neighbour lie one behind the other, and gemmforge
    clears the start of what a sum goes to even if the sum goes to a place behind it."""
    of = generated_kernels(
        tmp_path, names=("elastic",), flags=("--device_codegen=gemmforge",)
    )["elastic"]
    for member, count in enumerate(SUBSTEPS_OF_KERNELS):
        for face in range(4):
            statements = of[f"::_gpu_faceSubsteps_{face + 4 * member}"]
            written = [statement.leftTerm().name() for statement in statements]
            expected = [f"faceSubsteps({k})" for k in reversed(range(count))]
            assert written[-count:] == expected


def saying(ofFaces):
    """The number that says what a cell writes on each face, a bit for each of the KINDS."""
    bits = [flag for flags in ofFaces for flag in flags]
    return {
        "wantedOutputs": np.asarray(sum(int(flag) << k for k, flag in enumerate(bits)))
    }


def check_the_outputs_on_the_faces(of, member):
    """What a cell writes on its faces: with the bits for each face, that has to be what the
    kernels of the host for each of the outputs write, and nothing without the bit."""
    device = of[f"::_gpu_faceOutputs_{member}"]
    values = values_of(device, of["::addVelocity"])
    host = []
    for face in range(4):
        trace, derivatives = (
            results(kernel, values_of(kernel))
            for kernel in (of[f"::_faceTrace_{face}"], of[f"::_faceDerivatives_{face}"])
        )
        substeps = substeps_of(of, derivatives)[: SUBSTEPS_OF_KERNELS[member]]
        host.append((trace["faceTrace"], derivatives, substeps))
    # (every selection of the kinds comes to every face)
    assert KINDS == ("derivatives", "substeps", "copy", "sum", "displacement")
    for selection in range(2 ** len(KINDS)):
        expected = {}
        ofFaces = [
            [bool((selection + face) >> kind & 1) for kind in range(len(KINDS))]
            for face in range(4)
        ]
        values |= saying(ofFaces)
        for face, (trace, derivatives, substeps) in enumerate(host):
            ofDerivatives, ofSubsteps, copied, added, moved = ofFaces[face]

            expected[f"faceTraces({face})"] = trace

            buffer = trace if copied else values[f"faceBuffers({face})"]
            expected[f"faceBuffers({face})"] = buffer + trace if added else buffer

            for name, value in derivatives.items():
                target = name.replace(
                    "faceDerivatives(", f"faceBufferDerivatives({face},"
                )
                expected[target] = value if ofDerivatives else values[target]
            for substep, value in enumerate(substeps):
                target = f"faceBufferSubsteps({face},{substep})"
                expected[target] = value if ofSubsteps else values[target]

            target = f"faceDisplacements({face})"
            before = {"faceTrace": trace, "faceDisplacement": values[target]}
            after = results(of["::addVelocity"], values | before)["faceDisplacement"]
            expected[target] = after if moved else values[target]
        assert_same(results(device, values), expected)


@pytest.mark.parametrize("member", range(len(SUBSTEPS_OF_KERNELS)))
@pytest.mark.parametrize("configuration", CONFIGURATIONS)
def test_the_outputs_on_the_faces_in_one_kernel(kernels, configuration, member):
    check_the_outputs_on_the_faces(kernels[configuration], member)


def test_one_kernel_for_all_outputs_needs_conditions_of_one_bit(tmp_path):
    of = generated_kernels(tmp_path, names=("elastic",))["elastic"]
    assert "::_gpu_faceSubsteps_0" in of
    assert "::_gpu_faceOutputs_0" not in of


@pytest.mark.parametrize("basis", ["dubiner", "bernstein"])
def test_a_kernel_may_write_over_the_gap_behind_a_trace(tmp_path, basis):
    kernels = generated_kernels(
        tmp_path,
        names=(*PADDING, "viscoelastic"),
        basis=basis,
        features=("condition_bits", "padded"),
    )
    for name, of in kernels.items():
        operands = tensors(of["::_gpu_faceOutputs_0"])
        padded = {
            operands[f"{output}({face})"].attributes().padded
            for output in ("faceTraces", "faceBuffers")
            for face in range(4)
        }
        assert padded == {32 if name in PADDING else None}, name
        for member in range(len(SUBSTEPS_OF_KERNELS)):
            check_the_outputs_on_the_faces(of, member)


@pytest.mark.parametrize("features", [(), ("padded",)], ids=["", "padded"])
def test_a_kernel_fills_only_the_blocks_of_a_cell(tmp_path, features):
    """A kernel may write up to the end of the last block of an operand where the storage of each
    cell takes whole blocks, or where the code leaves a gap behind it. That columns are aligned
    is not enough: those of six doubles are, in the trace of a poroelastic cell as well, which is
    stored without a gap."""
    names = ("elastic", "acoustic", "viscoelastic", "poroelastic")
    kernels = generated_kernels(
        tmp_path,
        names=names,
        features=("chosen_operands", "condition_bits", *features),
        flags=("--device_layout_rule",),
    )
    trace = tensors(kernels["poroelastic"]["::_gpu_faceOutputs_0"])["faceTraces(0)"]
    assert trace.deviceLayout().alignedStride()
    for name in names:
        leavesGaps = "padded" in features and name in PADDING
        for kernel, statements in kernels[name].items():
            for operand in tensors(statements).values():
                block = operand.attributes().padded
                if block is not None and not leavesGaps:
                    size = 8 * operand.deviceLayout().requiredReals()
                    assert size % block == 0, (name, kernel, operand.name())


@pytest.mark.parametrize("configuration", CONFIGURATIONS)
def test_a_face_moves_with_its_cell(kernels, configuration):
    """The displacement of a face takes the velocities from the trace that the cell leaves
    there: they have to be those of the cell at the nodes of the face."""
    of = kernels[configuration]
    for face in range(4):
        trace = of[f"::_faceTrace_{face}"]
        values = values_of(trace)
        move = of["::addVelocity"]
        before = values_of(move, **results(trace, values))
        found = results(move, before)["faceDisplacement"] - before["faceDisplacement"]

        # the kernel of a surface with gravity takes the values of a cell at the nodes
        constants = tensors(of[f"::_fsgKernel_{face}"])
        atNodes = constants[f"V3mTo2nFace({face})"].values_as_ndarray()
        expected = atNodes @ values["I"] @ before["selectVelocity"]
        assert_same({"velocities": found}, {"velocities": expected})
