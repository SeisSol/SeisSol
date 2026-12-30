# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Tests of the fits of the normal stress that the strength of a fault may take.

strengthFitMatrices() gives them for every rule on the faults that SeisSol
comes with; an error there would still compile, and change the strength.
"""

import importlib.util  # noqa: F401 ; yateto expects importlib.util pre-loaded
from pathlib import Path

import numpy as np
import pytest

MATRICES = Path(__file__).resolve().parents[3] / "codegen" / "matrices"
RULES = sorted(MATRICES.glob("dr_*_matrices_*.json"))


@pytest.fixture(params=RULES, ids=lambda path: path.stem)
def rule(request):
    """The points and the weights of a rule on the faults."""
    from kernels.common import tensor_to_numpy
    from kernels.dynamic_rupture import quadratureRuleF64

    points, weights = quadratureRuleF64(request.param)
    return tensor_to_numpy(points), tensor_to_numpy(weights)


@pytest.fixture
def fits(rule):
    from kernels.dynamic_rupture import strengthFitMatrices

    return strengthFitMatrices(*rule)


def at_points(points, fit):
    """The matrix from the values at the points to those of the fit there."""
    from kernels.dynamic_rupture import faceCornerWeights

    return faceCornerWeights(points).T @ fit


def test_rules_found():
    # both families of the default builds, for every order
    assert len(RULES) >= 14


def test_corner_weights(rule):
    """The weights give a linear function at the points from its values at the corners."""
    from kernels.dynamic_rupture import faceCornerWeights

    points, _ = rule
    corners = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
    weights = faceCornerWeights(points)
    assert weights.shape == (3, len(points))
    np.testing.assert_allclose(weights.sum(axis=0), 1, atol=1e-14)
    np.testing.assert_allclose(weights.T @ corners, points, atol=1e-14)


def test_all_fits(rule, fits):
    points, _ = rule
    assert set(fits) == {(degree, p) for degree in (0, 1) for p in (0, 1, 2)}
    for fit in fits.values():
        assert fit.shape == (3, len(points))


def test_keeps_polynomials(rule, fits):
    """A fit of the degree d gives back a polynomial of the degree d."""
    points, _ = rule
    corners = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
    for (degree, _), fit in fits.items():
        np.testing.assert_allclose(fit @ np.ones(len(points)), 1, atol=1e-12)
        if degree == 1:
            np.testing.assert_allclose(fit @ points, corners, atol=1e-12)


def test_is_projection(rule, fits):
    """The fit of a fit is itself, and has as many degrees of freedom as its polynomials."""
    points, _ = rule
    for (degree, _), fit in fits.items():
        P = at_points(points, fit)
        np.testing.assert_allclose(P @ P, P, atol=1e-12)
        assert np.linalg.matrix_rank(P, tol=1e-9) == (1 if degree == 0 else 3)


def test_least_squares(rule, fits):
    """What a fit leaves out is orthogonal to its polynomials, in its weights."""
    points, weights = rule
    values = np.cos(3 * points[:, 0] + 5 * points[:, 1] ** 2)
    bubble = 27 * points[:, 0] * points[:, 1] * (1 - points.sum(axis=1))
    for (degree, p), fit in fits.items():
        residual = (at_points(points, fit) @ values - values) * weights * bubble**p
        np.testing.assert_allclose(residual.sum(), 0, atol=1e-13)
        if degree == 1:
            np.testing.assert_allclose(residual @ points, 0, atol=1e-13)


def test_average(rule, fits):
    """The degree 0 without a further weight is the average over the face."""
    _, weights = rule
    np.testing.assert_allclose(
        fits[0, 0], np.tile(weights / weights.sum(), (3, 1)), atol=1e-14
    )


def test_range(rule, fits):
    """How much wider than the range of the values at the points that of a fit can be.

    The documentation gives these numbers (docs/dynamic-rupture.rst). The average
    stays within the range of the values, a linear fit does not.
    """
    points, _ = rule
    bounds = {(1, 0): 2.3, (1, 1): 3.0, (1, 2): 3.6}
    for key, fit in fits.items():
        largest = np.abs(at_points(points, fit)).sum(axis=1).max()
        assert largest <= bounds.get(key, 1) * (1 + 1e-12)
