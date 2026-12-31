# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""The kernel of a device that takes the flux of a face from the numbers of its waves.

In an isotropic solid, the flux matrix of a face is made of its normal, four numbers for the
two sides of the face, and four for the medium of the cell (kernels.waveflux). The kernel with
these numbers has to do what the one with the matrices does.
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

# the order in which a stress and a strain have their six entries
VOIGT = ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2))

# an isotropic solid, the same in the whole cell, and no memory variables among the unknowns
FACTORED = [
    name
    for name, (equations, solver, _, mechanisms, *options) in CONFIGURATIONS.items()
    if not options
    and equations in ("elastic", "viscoelastic")
    and (mechanisms == 0 or solver == "linearckanelastic")
]

MATRICES, NUMBERS = "::gpu_faceCorrectors", "::gpu_faceCorrectorsFactored"

# those of them with a kernel that corrects a cell and predicts its next step along
JOINING = ["elastic"]


@pytest.fixture(scope="module", params=[1, 2], ids=["single", "fused"])
def kernels(request, tmp_path_factory):
    """The kernels of each configuration by their names, for one simulation and for two."""
    return generated_kernels(
        tmp_path_factory.mktemp("kernels"), request.param, flags=["--factored_flux=on"]
    )


def tensors(statements):
    return functools.reduce(lambda x, y: x | y, map(tensors_of, statements))


def stress_of(entries):
    stress = np.zeros((3, 3))
    for entry, (i, j) in zip(entries, VOIGT):
        stress[i, j] = stress[j, i] = entry
    return stress


def flux_of_solid(normal, medium, impedances, scale, lifted):
    """The matrix of a face: `scale` times the flux through it that a jump makes in the cell
    by the waves that run into it. A row for every quantity of the jump."""
    lame, mu, density = medium
    speeds = np.sqrt([mu / density, (lame + 2.0 * mu) / density])
    matrix = np.zeros((9, lifted))
    for quantity in range(9):
        jump = np.eye(9)[quantity]
        traction, velocity = stress_of(jump[:6]) @ normal, jump[6:]
        # the velocity behind the wave less the one in the cell, for the part of the jump along
        # the normal and for the one across it: the traction changes by Z times as much on the
        # side of the cell, and by -Z' times what the neighbour changes by on the other
        parts = np.outer(normal, normal)
        change = np.zeros(3)
        rate = np.zeros(3)
        for part, speed, outside in zip((np.eye(3) - parts, parts), speeds, impedances):
            step = -part @ (traction + outside * velocity) / (density * speed + outside)
            change += step
            # rho dv/dt = div(sigma)
            rate += speed * step
        strain = (np.outer(normal, change) + np.outer(change, normal)) / 2.0
        stress = lame * np.trace(strain) * np.eye(3) + 2.0 * mu * strain
        matrix[quantity, :6] = [-stress[i, j] for i, j in VOIGT]
        matrix[quantity, 6:9] = -rate
        for memory in range(9, lifted, 6):
            matrix[quantity, memory : memory + 6] = [-strain[i, j] for i, j in VOIGT]
    return scale * matrix


def numbers_of_solid(normal, medium, impedances, scale):
    """The numbers of a face and those of the cell, as kernels.waveflux describes them."""
    lame, mu, density = medium
    shear, pressure = np.sqrt([mu / density, (lame + 2.0 * mu) / density])
    shear_outside, pressure_outside = impedances
    a = scale / (density * shear + shear_outside)
    b = shear_outside * a
    along = scale / (density * pressure + pressure_outside)
    face = [*normal, a, b, along, pressure_outside * along, 0.0]
    return np.array(face), np.array([lame, mu, shear, pressure - shear])


def test_an_isotropic_solid_has_the_numbers(kernels):
    names = [name for name in CONFIGURATIONS if NUMBERS in kernels[name]]
    assert names == FACTORED


@pytest.mark.parametrize("option", ["auto", "on", "off"])
@pytest.mark.parametrize("features", [(), ("row_lanes",)], ids=["", "rows"])
@pytest.mark.parametrize("arch", ["sm_80", "sm_90", "sm_100a"])
def test_where_the_build_has_the_kernel(tmp_path, arch, features, option):
    """By default, where a thread gets a row of a trace with all its quantities."""
    flags = [f"--device_arch={arch}", f"--factored_flux={option}"]
    kernels = generated_kernels(
        tmp_path, names=["elastic"], features=features, flags=flags
    )
    faster = arch != "sm_80" and features == ("row_lanes",)
    assert (NUMBERS in kernels["elastic"]) == {
        "auto": faster,
        "on": True,
        "off": False,
    }[option]


def operands_of(kernels, medium, impedances_outside):
    """Operands of the two kernels for a cell of the given medium with four faces that lie
    askew, the first of them a free surface, which has nothing behind it."""
    operands = {
        key: random_value(key, tensor) for key, tensor in tensors(kernels).items()
    }
    lifted = operands["faceAplusT(0)"].shape[1]
    seed = np.random.default_rng(5)
    for face in range(4):
        normal = seed.normal(size=3)
        normal /= np.linalg.norm(normal)
        impedances = np.zeros(2) if face == 0 else impedances_outside(seed)
        scale = -seed.uniform(0.5, 1.5)
        operands[f"faceAplusT({face})"] = flux_of_solid(
            normal, medium, impedances, scale, lifted
        )
        operands[f"faceFluxNumbers({face})"], operands["cellFluxNumbers"] = (
            numbers_of_solid(normal, medium, impedances, scale)
        )
    return operands


def check(kernels, operands, given, tolerance):
    """The kernel with the numbers makes of the operands `given` what the one with the
    matrices makes of `operands`, in relation to the largest change of the cell."""
    with_matrices, with_numbers = kernels
    expected = run(with_matrices, operands)
    result = run(with_numbers, given)
    target = "Q" if "Q" in expected else "Qext"
    change = np.abs(expected[target] - operands[target]).max()
    assert change > 0.0
    assert result[target].dtype == given[target].dtype
    np.testing.assert_allclose(
        result[target], expected[target], rtol=0.0, atol=tolerance * change
    )


@pytest.mark.parametrize("name", FACTORED)
def test_the_numbers_make_the_flux_of_the_matrices(kernels, name):
    both = [kernels[name][kernel] for kernel in (MATRICES, NUMBERS)]
    # (another medium behind a face can have any impedances)
    operands = operands_of(
        sum(both, []), np.array([2.0, 1.5, 0.7]), lambda seed: seed.uniform(0.0, 3.0, 2)
    )
    check(both, operands, operands, 1e-12)


@pytest.mark.parametrize("name", FACTORED)
def test_a_soft_solid_loses_no_digits(kernels, name):
    """In single precision, with shear waves that are 300 times slower than the pressure waves
    (a water-saturated mud): the numbers of the two differ as much."""
    both = [kernels[name][kernel] for kernel in (MATRICES, NUMBERS)]
    medium = np.array([2.0, 2.2e-5, 0.7])
    own = np.sqrt(medium[2] * np.array([medium[1], medium[0] + 2.0 * medium[1]]))
    operands = operands_of(
        sum(both, []), medium, lambda seed: seed.uniform(0.5, 2.0) * own
    )
    single = {
        key: value.astype(np.float32) if value.dtype == np.float64 else value
        for key, value in operands.items()
    }
    check(both, operands, single, 3e-6)


@pytest.mark.parametrize("member", range(2))
@pytest.mark.parametrize("name", JOINING)
def test_a_joined_step_takes_the_numbers_as_well(kernels, name, member):
    correctors = kernels[name][NUMBERS]
    predictor, joined = (
        kernels[name][f"::_gpu_{kind}_{member}"]
        for kind in ("derivative", "joinedStep")
    )
    operands = {
        key: random_value(key, tensor)
        for key, tensor in tensors([*correctors, *predictor, *joined]).items()
    }
    corrected = run(correctors, operands)["Q"]
    assert np.abs(corrected - operands["Q"]).max() > 0.0
    expected = run(predictor, operands | {"Q": corrected})
    result = run(joined, operands)
    assert not any(key.startswith("faceAplusT") for key in tensors(joined))
    for key in ("Q", "I", *(key for key in expected if key.startswith("dQ("))):
        scale = np.abs(expected[key]).max()
        np.testing.assert_allclose(result[key], expected[key], atol=1e-10 * scale)
