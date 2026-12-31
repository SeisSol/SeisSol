# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""What a friction law reads of the cells at a fault, and how they get the flux of what it
imposes.

A fault hands a cell the traction, as the trace of a neighbour that the corrector of the cell
reads (tractionTraces), and reads no more of the two sides than their Riemann problem has
(projectFaultLoad). Where the traction is not enough, it reads the states of both sides
(projectTracesToDR), and each cell lifts the state itself (nodalFlux). See
aderdg.faultHandsTraction.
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

# the two orders in which a stress has its six entries, and the solids that have one
VOIGT = ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2))
FLUIDS = ("acoustic", "viscoacoustic")

# a corrector with one flux matrix for the whole face, and stresses that a velocity follows
# from: neither a porous solid, whose traction leaves the pressure of its fluid open, nor cells
# whose material or normal varies along the face
HANDED = [
    name
    for name, (equations, _, _, _, *options) in CONFIGURATIONS.items()
    if not options and equations != "poroelastic"
]


@pytest.fixture(scope="module")
def kernels(tmp_path_factory):
    """The kernels of each configuration by their names."""
    return generated_kernels(tmp_path_factory.mktemp("kernels"))


@pytest.fixture(scope="module", params=["dubiner", "bernstein"])
def handing(request, tmp_path_factory):
    """The kernels of the configurations whose faults hand the traction, in either basis: they
    keep the derivatives of a lower degree in different ways."""
    directory = tmp_path_factory.mktemp("handing")
    return generated_kernels(directory, names=HANDED, basis=request.param)


def tensors(statements):
    return functools.reduce(lambda x, y: x | y, map(tensors_of, statements))


def into_fault(quantities, fluid):
    """The rotation of a state into the coordinates of a fault that lies askew, transposed as
    the kernels take it."""
    axes, _ = np.linalg.qr(np.random.default_rng(3).uniform(-1.0, 1.0, (3, 3)))
    rotation = np.eye(quantities)
    if fluid:
        rotation[1:4, 1:4] = axes
        return rotation.T
    # what a stress of each entry alone, and of its mirror image, looks like; also for the
    # quantities of the attenuation, which are strains and do not matter here
    for column, (k, l) in enumerate(VOIGT):
        stress = np.zeros((3, 3))
        stress[k, l] = stress[l, k] = 1.0
        turned = axes @ stress @ axes.T
        rotation[:6, column] = [turned[i, j] for i, j in VOIGT]
    rotation[6:9, 6:9] = axes
    return rotation.T


@pytest.mark.parametrize("prefix", ["", "gpu_"])
@pytest.mark.parametrize("name", CONFIGURATIONS)
def test_a_cell_gets_the_traction_or_lifts_the_state(kernels, name, prefix):
    traces = f"dynamicRupture::{prefix}tractionTraces"
    # one for each face of a cell, and for each of the two sides of the fault
    lifts = {f"dynamicRupture::_{prefix}nodalFlux_{member}" for member in range(8)}
    expected = {traces} if name in HANDED else lifts
    assert (lifts | {traces}) & kernels[name].keys() == expected


@pytest.mark.parametrize("prefix", ["", "gpu_"])
@pytest.mark.parametrize("name", CONFIGURATIONS)
def test_a_friction_law_reads_the_riemann_problem_or_the_states(kernels, name, prefix):
    load = f"dynamicRupture::{prefix}projectFaultLoad"
    states = {f"dynamicRupture::_{prefix}projectTracesToDR_{side}" for side in range(2)}
    expected = {load} if name in HANDED else states
    assert (states | {load}) & kernels[name].keys() == expected


def state_of_a_side(kernels, relation):
    """The kernel that evaluates the trace of a side at the points of the fault."""
    name = f"_evaluateAndRotateTraceAtInterpolationPoints_{relation}"
    return kernels[f"dynamicRupture::{name}"]


def random_values(kernels):
    """Values for all operands of the kernels."""
    operands = functools.reduce(lambda x, y: x | y, map(tensors, kernels))
    return {key: random_value(key, tensor) for key, tensor in operands.items()}


@pytest.mark.parametrize("prefix", ["", "gpu_"])
@pytest.mark.parametrize("name", HANDED)
def test_the_load_is_formed_of_the_states_of_both_sides(handing, name, prefix):
    load = handing[name][f"dynamicRupture::{prefix}projectFaultLoad"]
    read = [state_of_a_side(handing[name], relation) for relation in range(2)]
    operands = random_values([load, *read])
    steps = sum(key.startswith("faultLoadDR(") for key in operands)

    # The kernel reads no more rows of a trace than the derivative has degrees of freedom: the
    # traces have to be those of a cell.
    leave = handing[name]["::_faceDerivatives_1"]
    for side in ("Plus", "Minus"):
        cell = {
            key: random_value(key + side, tensor)
            for key, tensor in tensors(leave).items()
        }
        traces = run(leave, cell)
        for k in range(steps):
            operands[f"faceDerivatives{side}({k})"] = traces[f"faceDerivatives({k})"]

    # (the matrices of the load have the rotation in them)
    operands["TinvT"] = np.eye(operands["TinvT"].shape[0])
    loads = run(load, operands)
    for step in range(steps):
        expected = 0.0
        for relation, side in enumerate(("Plus", "Minus")):
            trace = sum(
                operands[f"coeffDR({step * steps + k})"]
                * operands[f"faceDerivatives{side}({k})"]
                for k in range(steps)
            )
            state = run(read[relation], operands | {"faceTraceNeighbor": trace})
            matrix = operands[f"faultLoadMatrix({relation})"]
            expected = expected + state["QInterpolated"] @ matrix
        found = loads[f"faultLoadDR({step})"]
        np.testing.assert_allclose(found, expected, atol=1e-11 * np.abs(expected).max())


def test_gemmforge_writes_the_start_of_the_load_last(tmp_path):
    """The points in time of the load lie one behind the other, and gemmforge clears the start
    of what a sum goes to even if the sum goes to a place behind it."""
    of = generated_kernels(
        tmp_path, names=("elastic",), flags=("--device_codegen=gemmforge",)
    )["elastic"]
    written = [
        statement.leftTerm().name()
        for statement in of["dynamicRupture::gpu_projectFaultLoad"]
    ]
    points = [name for name in written if name.startswith("faultLoadDR(")]
    assert len(points) > 1
    assert points == [f"faultLoadDR({k})" for k in reversed(range(len(points)))]


@pytest.mark.parametrize("prefix", ["", "gpu_"])
@pytest.mark.parametrize("name", HANDED)
def test_the_fault_reads_the_traction_back_out_of_the_traces(kernels, name, prefix):
    statements = kernels[name][f"dynamicRupture::{prefix}tractionTraces"]
    read = [state_of_a_side(kernels[name], relation) for relation in range(2)]
    operands = random_values([statements, *read])
    fluid = CONFIGURATIONS[name][0] in FLUIDS
    seen = [0] if fluid else [0, 3, 5]
    operands["TinvT"] = into_fault(operands["TinvT"].shape[0], fluid)
    # the stresses with a traction: the columns of the tractions of the rotation back
    operands["tractionRotation"] = np.linalg.inv(operands["TinvT"])[seen]

    # the traction of a state that the trace of a cell can have, in the coordinates of the fault
    state = run(read[0], operands)["QInterpolated"]
    imposed = np.zeros_like(operands["imposedTraction"])
    imposed[:, : len(seen)] = state[:, seen]
    traces = run(statements, operands | {"imposedTraction": imposed})
    traction = np.zeros_like(state)
    traction[:, seen] = state[:, seen]

    # the cell of the minus side reads it as the trace of the plus side, and the other way round
    for relation, trace in ((0, "tractionTrace(1)"), (1, "tractionTrace(0)")):
        values = run(read[relation], operands | {"faceTraceNeighbor": traces[trace]})
        np.testing.assert_allclose(
            values["QInterpolated"], traction, atol=1e-10 * np.abs(state).max()
        )
