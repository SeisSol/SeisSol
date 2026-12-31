# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""How the cells at a fault get the flux of the state that the friction law imposes.

A fault hands a cell the traction, as the trace of a neighbour that the corrector of the cell
reads (tractionTraces); where that is not enough, each cell lifts the state itself
(nodalFlux). See aderdg.faultHandsTraction.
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
@pytest.mark.parametrize("name", HANDED)
def test_the_fault_reads_the_traction_back_out_of_the_traces(kernels, name, prefix):
    statements = kernels[name][f"dynamicRupture::{prefix}tractionTraces"]
    read = [
        kernels[name][
            f"dynamicRupture::_evaluateAndRotateTraceAtInterpolationPoints_{relation}"
        ]
        for relation in range(2)
    ]
    operands = {
        key: random_value(key, tensor)
        for key, tensor in functools.reduce(
            lambda x, y: x | y, map(tensors, [statements, *read])
        ).items()
    }
    fluid = CONFIGURATIONS[name][0] in FLUIDS
    seen = [0] if fluid else [0, 3, 5]
    operands["TinvT"] = into_fault(operands["TinvT"].shape[0], fluid)
    # the stresses with a traction: the columns of the tractions of the rotation back
    operands["tractionRotation"] = np.linalg.inv(operands["TinvT"])[seen]

    # a state that the trace of a cell can have, in the coordinates of the fault
    state = run(read[0], operands)["QInterpolated"]
    traces = run(statements, operands | {"imposedState": state})
    traction = np.zeros_like(state)
    traction[:, seen] = state[:, seen]

    # the cell of the minus side reads it as the trace of the plus side, and the other way round
    for relation, trace in ((0, "tractionTrace(1)"), (1, "tractionTrace(0)")):
        values = run(read[relation], operands | {"faceTraceNeighbor": traces[trace]})
        np.testing.assert_allclose(
            values["QInterpolated"], traction, atol=1e-10 * np.abs(state).max()
        )
