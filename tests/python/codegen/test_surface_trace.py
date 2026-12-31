# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""What a face of the free surface with gravity hands its cell on a device: the pressure of
what it displaces, as the trace of a neighbour (kernels.surface_displacement.addSurfaceTrace).
It has to do to the surface and to the cell what the kernels fsgKernel and fsgFlux do on the
host.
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

TRACE = "::gpu_fsgTrace"
# (not where the material varies in a cell, or with more than the traction of a solid)
HANDING = [
    name
    for name, configuration in CONFIGURATIONS.items()
    if len(configuration) == 4 and configuration[0] != "poroelastic"
]


@pytest.fixture(scope="module", params=["dubiner", "bernstein"])
def kernels(request, tmp_path_factory):
    directory = tmp_path_factory.mktemp(f"surface-{request.param}")
    return generated_kernels(directory, basis=request.param)


def tensors(statements):
    return functools.reduce(lambda x, y: x | y, map(tensors_of, statements), {})


def rotation(quantities, inverse):
    """The rotation of the quantities of a solid or a fluid out of the coordinates of a face
    with a random normal, or back: of the stress and the velocity. The memory variables behind
    them, which no kernel here reads, it leaves as they are."""
    axes, _ = np.linalg.qr(np.random.default_rng(5).normal(size=(3, 3)))
    axes *= np.sign(np.linalg.det(axes))
    axes = axes.T if inverse else axes

    def of_stress(rotation):
        entries = [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)]
        result = np.zeros((6, 6))
        for column, (i, j) in enumerate(entries):
            stress = np.zeros((3, 3))
            stress[i, j] = stress[j, i] = 1.0
            rotated = rotation @ stress @ rotation.T
            result[:, column] = [rotated[entry] for entry in entries]
        return result

    result = np.eye(quantities)
    offset = 1 if quantities < 9 else 6
    if offset == 6:
        result[:6, :6] = of_stress(axes)
    result[offset : offset + 3, offset : offset + 3] = axes
    return result


def test_which_configurations_have_the_kernel(kernels):
    assert {name for name in CONFIGURATIONS if TRACE in kernels[name]} == set(HANDING)
    # (and the others the two that it takes the place of)
    for name, of in kernels.items():
        for kernel in ("::_gpu_fsgKernel_0", "::_gpu_fsgFlux_0"):
            assert (kernel in of) == (name not in HANDING), name


@pytest.mark.parametrize("name", HANDING)
def test_the_trace_does_what_the_flux_does(kernels, name):
    of = kernels[name]
    trace, correctors = of["::gpu_fsgTrace"], of["::gpu_faceCorrectors"]
    operands = {
        key: random_value(key, tensor)
        for statements in of.values()
        for key, tensor in tensors(statements).items()
    }
    for matrix in ("T", "Tinv"):
        operands[matrix] = rotation(len(operands[matrix]), inverse=matrix == "Tinv")
    gravity, density = 9.81, 1.3
    operands["g2m"] = np.asarray(-2.0 * gravity)
    operands["rho"] = np.asarray(density)
    operands["rhoG"] = np.asarray(density * gravity)

    # what the condition leaves of the flux of the state outside in the operator of a face
    normal_stresses = np.flatnonzero(operands["mainStressSelect"])
    operator = (
        -2.0
        * operands["Tinv"][normal_stresses].T
        @ operands["AminusT"][normal_stresses]
    )
    target = "Qext" if "Qext" in tensors(correctors) else "Q"
    outside = "faceTracesNeighbor"
    for face in range(4):
        moved = run(of[f"::_fsgKernel_{face}"], operands)
        operands["averageNormalDisplacement"] = moved["Iint"][:, 0]
        lifted = run(of[f"::_fsgFlux_{face}"], operands)[target] - operands[target]

        derivatives = run(of[f"::_gpu_faceDerivatives_{face}"], operands)
        handed = run(trace, operands | derivatives)
        np.testing.assert_allclose(
            handed["faceDisplacement"], moved["faceDisplacement"], rtol=1e-11
        )

        of_face = {f"faceAplusT({face})": operator}
        nothing = {f"{outside}({face})": np.zeros_like(handed["faceTrace"])}
        with_trace, without = (
            run(correctors, operands | of_face | read)[target]
            for read in ({f"{outside}({face})": handed["faceTrace"]}, nothing)
        )
        assert np.abs(lifted).max() > 1.0
        np.testing.assert_allclose(
            with_trace - without, lifted, atol=1e-10 * np.abs(lifted).max(), rtol=0.0
        )
