# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""The kernel of a device that takes the traces of a corrector from the time integrals.

In the Bernstein basis, the trace of a cell on one of its faces is a part of its modes. So the
correctors of a cell can pick it out of the time integrals themselves, of the cell and of its
neighbours (readsIntegrals in aderdg.py). Which part of a neighbour that is depends on the face
that the neighbour has there, a number that the cell brings along. The kernel has to do what the
one that reads finished traces does.

A cell with a neighbour that takes several steps within one of its own leaves it the time integrals
over each of these: its predictor writes them along, or a kernel makes them of the time derivatives.
"""

import functools
import itertools

import numpy as np
import pytest
from kernel_values import (
    CONFIGURATIONS,
    generated_kernels,
    random_value,
    run,
    tensors_of,
)
from kernels.aderdg.aderdg import SUBSTEPS_OF_KERNELS

TRACES = "::gpu_faceTraces"
MATRICES, NUMBERS = "::gpu_faceCorrectors", "::gpu_faceCorrectorsFactored"
INTEGRALS = "::gpu_integralCorrectors"
SUBSTEPS = [f"::_gpu_substepIntegrals_{k}" for k in range(len(SUBSTEPS_OF_KERNELS))]
# the predictor that writes the time derivatives, the one that keeps them, and those that write the
# integrals over the steps of a neighbour along
WRITING, KEEPING, *DIVIDING = [
    f"::_gpu_derivative_{k}" for k in range(2 + len(SUBSTEPS_OF_KERNELS))
]

# one material in the whole cell, from order 3 on, but not the poroelastic medium, whose flux has a
# part that is not in the jump of the two traces
READING = [
    name
    for name, (equations, _, order, *_, options) in (
        (name, (*configuration, None)[:5])
        for name, configuration in CONFIGURATIONS.items()
    )
    if equations != "poroelastic" and order > 2 and options is None
]


def kernels_of(directory, basis="bernstein", features=("chosen_operands",), **options):
    return generated_kernels(directory, basis=basis, features=features, **options)


@pytest.fixture(scope="module", params=["off", "on"], ids=["", "numbers"])
def kernels(request, tmp_path_factory):
    """The kernels of each configuration by their names, with the flux of a face from its matrix
    or, where it has them, from the numbers of its waves."""
    flags = [f"--factored_flux={request.param}"]
    return kernels_of(tmp_path_factory.mktemp("kernels"), flags=flags)


def tensors(statements):
    return functools.reduce(lambda x, y: x | y, map(tensors_of, statements))


def test_which_configurations_have_the_kernel(kernels):
    assert READING == ["elastic", "acoustic", "viscoelastic", "acoustic-high"]
    for kernel in (INTEGRALS, *SUBSTEPS):
        assert [name for name in CONFIGURATIONS if kernel in kernels[name]] == READING


def test_what_the_kernel_needs(tmp_path_factory):
    """A trace that is a part of the modes, a TensorForge that lets every cell pick its own, and
    a single simulation."""
    for options in (
        {"basis": "dubiner"},
        {"features": ()},
        {"simulations": 2},
    ):
        directory = tmp_path_factory.mktemp("kernels")
        kernels = kernels_of(directory, names=READING, **options)
        for kernel in (INTEGRALS, *SUBSTEPS, *DIVIDING):
            assert not any(kernel in kernels[name] for name in READING)


def traces_of(kernels, integral):
    """What a cell with this time integral leaves on its faces for its neighbours."""
    statements = kernels[TRACES]
    operands = {
        name: random_value(name, tensor) for name, tensor in tensors(statements).items()
    }
    assert "I" in operands
    written = run(statements, operands | {"I": integral})
    if "faceTracesBlock" in written:
        return [written["faceTracesBlock"][..., face] for face in range(4)]
    return [written[f"faceTraces({face})"] for face in range(4)]


@pytest.mark.parametrize(
    "backend, arch, features, preferring",
    [
        ("cuda", "sm_80", ("row_lanes",), []),
        ("cuda", "sm_90", (), []),
        ("cuda", "sm_90", ("row_lanes",), ["s4", "s5", "d3"]),
        ("hip", "gfx942", (), []),
        ("oneapi", "pvc", (), ["s4"]),
    ],
)
def test_where_the_kernel_is_the_faster_one(
    tmp_path, monkeypatch, backend, arch, features, preferring
):
    """Where a thread has a row of a trace, and on an Intel Max up to order 4 in single
    precision. The C++ code takes the kernel by default if the generated header says so.
    """
    variants = ["s4", "s5", "d3"]
    for name in variants:
        precision, order = name
        configuration = ("elastic", "linearck", int(order), 0, {"precision": precision})
        monkeypatch.setitem(CONFIGURATIONS, name, configuration)
    flags = [f"--device_backend={backend}", f"--device_arch={arch}"]
    features = ("chosen_operands", *features)
    kernels_of(tmp_path, names=variants, features=features, flags=flags)
    for name in variants:
        [header] = (tmp_path / "output" / name).rglob("operatorlayout.h")
        said = "constexpr bool PrefersIntegrals = true;" in header.read_text()
        assert said == (name in preferring)


@pytest.mark.parametrize("name", READING)
def test_the_kernel_does_what_the_one_with_traces_does(kernels, name):
    of = kernels[name]
    reading = of[INTEGRALS]
    correctors = of.get(NUMBERS, of[MATRICES])
    operands = {
        key: random_value(key, tensor)
        for key, tensor in tensors([*correctors, *reading]).items()
    }
    # the kernel is handed no traces, and not what it does not say
    assert not any(key.startswith("faceTraces") for key in tensors(reading))
    own = traces_of(of, operands["I"])
    outside = [traces_of(of, operands[f"INeighbor({face})"]) for face in range(4)]
    # (with memory variables, the faces lift into the extended field of the step)
    target = "Qext" if "Qext" in operands else "Q"
    before = operands[target]
    changes = []
    # every face of the cell at every face of a neighbour, once
    for shift in range(4):
        sides = [(face + shift) % 4 for face in range(4)]
        for face, side in enumerate(sides):
            operands[f"neighborSide({face})"] = np.asarray(side)
            operands[f"faceTraces({face})"] = own[face]
            operands[f"faceTracesNeighbor({face})"] = outside[face][side]
        expected = run(correctors, operands)[target]
        result = run(reading, operands)[target]
        change = np.abs(expected - before).max()
        assert change > 0.0
        np.testing.assert_allclose(result, expected, atol=1e-12 * change, rtol=0.0)
        changes.append(expected - before)
    # (it does matter which face the neighbour has there)
    for one, other in itertools.combinations(changes, 2):
        assert np.abs(one - other).max() > 1e-3 * np.abs(one).max()


def values_of(statements, **given):
    """A value for every operand of a kernel, random but for those given."""
    return {
        name: random_value(name, tensor) for name, tensor in tensors(statements).items()
    } | given


def integral_over(kernels, derivatives, powers):
    """The time integral of a cell over an interval, from its time derivatives, as the host
    evaluates it for the scalars `powers` of the interval."""
    names = ("::derivativeTaylorExpansion", "::derivativeTaylorExpansionEla")
    (statements,) = (kernels[name] for name in names if name in kernels)
    given = derivatives | {f"power({k})": power for k, power in enumerate(powers)}
    return run(statements, values_of(statements, **given))["I"]


def powers_of(statements, substep):
    """The scalars of a kernel for one of the steps of a neighbour."""
    operands = values_of(statements)
    count = sum(name.startswith(f"substepPower({substep},") for name in operands)
    assert count > 0
    return [operands[f"substepPower({substep},{k})"] for k in range(count)]


@pytest.mark.parametrize("name", READING)
def test_the_integrals_over_the_steps_of_a_neighbour(kernels, name):
    of = kernels[name]
    for kernel, count in zip(SUBSTEPS, SUBSTEPS_OF_KERNELS):
        statements = of[kernel]
        operands = values_of(statements)
        derivatives = {key: x for key, x in operands.items() if key.startswith("dQ(")}
        written = run(statements, operands)
        results = {key for key in written if key.startswith("substepIntegrals")}
        assert results == {f"substepIntegrals({k})" for k in range(count)}
        for substep in range(count):
            powers = powers_of(statements, substep)
            np.testing.assert_allclose(
                written[f"substepIntegrals({substep})"],
                integral_over(of, derivatives, powers),
                rtol=1e-12,
                atol=1e-12,
            )


@pytest.mark.parametrize("name", READING)
def test_a_predictor_writes_these_integrals_along(kernels, name):
    """The predictor with these integrals does what the one that keeps the time derivatives does,
    and what makes them of the derivatives."""
    of = kernels[name]
    # (the solver with memory variables apart has one predictor, which writes the derivatives)
    assert (KEEPING in of) == (name != "viscoelastic")
    for kernel, integrals, count in zip(DIVIDING, SUBSTEPS, SUBSTEPS_OF_KERNELS):
        assert (kernel in of) == (KEEPING in of)
        if kernel not in of:
            continue
        names = (kernel, KEEPING, WRITING, integrals)
        operands = values_of([statement for name in names for statement in of[name]])
        written = run(of[kernel], operands)
        kept = run(of[KEEPING], operands)
        for target in ("Q", "I"):
            assert np.abs(written[target] - operands[target]).max() > 0.0
            np.testing.assert_allclose(written[target], kept[target], atol=1e-12)
        derivatives = {
            key: x
            for key, x in run(of[WRITING], operands).items()
            if key.startswith("dQ(")
        }
        expected = run(of[integrals], operands | derivatives)
        for substep in range(count):
            target = f"substepIntegrals({substep})"
            np.testing.assert_allclose(
                written[target], expected[target], rtol=1e-11, atol=1e-11
            )
