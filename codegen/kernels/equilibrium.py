# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
"""The pre-run that brings the initial stress into balance (docs/initial-stress.rst).

It propagates waves whose stress is the whole one, under the weight, and takes
the motion out of them:

    dq/dt + A dq/dx = g e_v - s e_v e_v^T q,

with the gravity g, which accelerates every medium alike, the rate s, and the
velocities e_v, of which g has the vertical one. What is left at rest carries
the weight.

That state has to be one that a timestep leaves as it is, whatever its width, and
whichever cluster the cell and its neighbors are in. The time predictor of a cell
expands its unknowns in time by the equations of the waves alone, with which the
stress at rest starts to move. So the first derivative gets the gravity as well;
as it is the same everywhere in the cell, A finds no gradient in it, and the
higher derivatives do not have it. Then the predictor of a state at rest is this
state. The correction takes the gravity over the timestep, together with the
tractions that the boundary of the cell holds, which are constant in time too, and
the damping leaves a velocity of zero alone.
"""

import numpy as np
from kernels.common import (
    generate_kernel_name_prefix,
    numpy_to_tensor,
    tensor_to_numpy,
)
from kernels.multsim import OptionalDimTensor
from yateto import Scalar


def constant_function(aderdg):
    """The coefficients of the function that is one everywhere in the cell."""
    projection = tensor_to_numpy(aderdg.db.projectQP)
    if aderdg.multipleSimulations > 1:
        projection = projection.T
    coefficients = projection.sum(axis=1)
    # (apart from rounding, the functions of higher degree have no part in it)
    coefficients[np.abs(coefficients) < 1e-12 * np.abs(coefficients).max()] = 0.0
    return coefficients


def addKernels(generator, aderdg, targets):
    """Adds the kernels of the pre-run, for a solver whose time predictor is a
    Taylor expansion:

    - `equilibriumWeightIntegral` and `equilibriumWeightDerivative` add the
      acceleration of the weight, times a factor (equilibriumWeight), to the time
      integral of a cell, and to its first time derivative,
    - `equilibrium` ends the timestep (of the width equilibriumTimestep) of a cell:
      its unknowns change at the constant rate `equilibriumRate`, and its
      velocities lose the share equilibriumLoss."""
    if not hasattr(aderdg, "dQs"):
        return

    quantities = aderdg.numQuantities()
    velocities = aderdg.mapToVelocities()[:, :3]

    vertical = numpy_to_tensor(
        "equilibriumVertical",
        np.outer(constant_function(aderdg), velocities[:, 2]),
    )
    # (as many quantities as the unknowns, which may hold memory variables besides)
    selected = numpy_to_tensor(
        "equilibriumVelocities",
        np.diag(velocities.sum(axis=1)[:quantities]),
    )
    rate = OptionalDimTensor(
        "equilibriumRate",
        aderdg.Q.optName(),
        aderdg.Q.optSize(),
        aderdg.Q.optPos(),
        aderdg.I.shape()[-2:],
        alignStride=True,
    )
    weight = Scalar("equilibriumWeight")
    timestep = Scalar("equilibriumTimestep")
    loss = Scalar("equilibriumLoss")

    acceleration = weight * vertical["kp"]
    if aderdg.Q.hasOptDim():
        # all simulations that a cell holds carry the same weight
        simulations = numpy_to_tensor(
            "equilibriumSimulations", np.ones(aderdg.Q.optSize())
        )
        acceleration = acceleration * simulations["s"]

    for target in targets:
        prefix = generate_kernel_name_prefix(target)
        for name, state in (
            ("equilibriumWeightIntegral", aderdg.I),
            ("equilibriumWeightDerivative", aderdg.dQs[1]),
        ):
            generator.add(
                f"{prefix}{name}",
                state["kp"] <= state["kp"] + acceleration,
                target=target,
            )
        generator.add(
            f"{prefix}equilibrium",
            [
                aderdg.Q["kp"] <= aderdg.Q["kp"] + timestep * rate["kp"],
                aderdg.Q["kp"]
                <= aderdg.Q["kp"] - loss * aderdg.Q["kq"] * selected["qp"],
            ],
            target=target,
        )
