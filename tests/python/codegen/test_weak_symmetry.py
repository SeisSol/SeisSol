# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Tests of the stress fields that the cells at a fault get for a symmetry that holds only weakly.

referenceFields() computes them when the code is generated; an error there would still compile, and
be a fault that slips a little differently. So these tests take the fields at points, and hold them
against what the kernels and the setup rely on.
"""

import importlib.util  # noqa: F401 ; yateto expects importlib.util pre-loaded
from functools import lru_cache
from pathlib import Path

import numpy as np
import pytest

MATRICES = Path(__file__).resolve().parents[3] / "codegen" / "matrices"
ORDERS = (2, 3, 4, 5, 6)
SIDES = range(4)


@lru_cache(maxsize=None)
def fields(order, side):
    from kernels.weak_symmetry import referenceFields

    return referenceFields(order, side)


def tensors(symmetric, antisymmetric=None):
    """Return the tensors of the fields from their components: 3 x 3 x functions x fields."""
    from kernels.weak_symmetry import ANTISYMMETRIC, SYMMETRIC

    result = np.zeros((3, 3, len(symmetric), symmetric.shape[-1]))
    for k, (i, j) in enumerate(SYMMETRIC):
        result[i, j] += symmetric[:, k]
        if i != j:
            result[j, i] += symmetric[:, k]
    if antisymmetric is not None:
        for k, (i, j) in enumerate(ANTISYMMETRIC):
            result[i, j] += antisymmetric[:, k]
            result[j, i] -= antisymmetric[:, k]
    return result


def tractions(tensor, normal, functions):
    """Return tau n at points: points x 3 x fields."""
    return np.einsum("j,ijlf,pl->pif", normal, tensor, functions)


@pytest.fixture(params=ORDERS)
def order(request):
    return request.param


@pytest.fixture(params=SIDES)
def side(request):
    return request.param


# --- the basis functions -----------------------------------------------------


@pytest.mark.parametrize(
    "path", sorted(MATRICES.glob("dr_*_matrices_*.json")), ids=lambda path: path.stem
)
def test_functions_at_fault(path):
    """The functions computed here are those of the matrices of the kernels: at the points on the
    faults, on both sides."""
    from kernels import dubiner
    from kernels.common import tensor_to_numpy
    from kernels.weak_symmetry import facePoints
    from yateto.input import parseJSONMatrixFile

    order = int(path.stem.split("_")[-1])
    db = parseJSONMatrixFile(str(path), dict())
    points = tensor_to_numpy(db.quadpoints)
    for relation in range(2):
        for side in SIDES:
            values, _ = dubiner.sample(order - 1, facePoints(side, relation, points))
            np.testing.assert_allclose(
                values, tensor_to_numpy(db.V3mTo2n[side, relation]), atol=1e-12
            )


def test_functions_orthogonal(order):
    from kernels import dubiner

    points, weights = dubiner.rule(2 * order)
    values, _ = dubiner.sample(order, points)
    mass = values.T @ (weights[:, None] * values)
    assert values.shape[1] == dubiner.count(order)
    np.testing.assert_allclose(mass, np.diag(np.diag(mass)), atol=1e-15)

    points, weights = dubiner.rule(2 * order, dim=2)
    values = dubiner.sampleFace(order, points)
    mass = values.T @ (weights[:, None] * values)
    assert values.shape[1] == dubiner.count(order, dim=2)
    np.testing.assert_allclose(mass, np.diag(np.diag(mass)), atol=1e-15)


def test_gradients(order):
    """The gradients are those of the functions, by differences of the fourth order."""
    from kernels import dubiner

    points = np.random.default_rng(1).dirichlet(np.ones(4), 10)[:, :3]
    _, gradients = dubiner.sample(order, points)
    h = 1e-3
    for axis in range(3):
        step = h * np.eye(3)[axis]
        ahead, before = (dubiner.sample(order, points + s * step)[0] for s in (1, -1))
        far, back = (dubiner.sample(order, points + s * step)[0] for s in (2, -2))
        slope = (8 * (ahead - before) - (far - back)) / (12 * h)
        np.testing.assert_allclose(gradients[:, :, axis], slope, atol=1e-6)


def test_rules():
    """The rules give the volume and the moments of the reference cell and face."""
    from math import factorial

    from kernels import dubiner

    for degree in range(8):
        points, weights = dubiner.rule(degree)
        for i in range(degree + 1):
            for j in range(degree + 1 - i):
                k = degree - i - j
                exact = factorial(i) * factorial(j) * factorial(k)
                exact /= factorial(degree + 3)
                values = np.prod(points ** np.array([i, j, k]), axis=1)
                np.testing.assert_allclose(weights @ values, exact, rtol=1e-12)
        points, weights = dubiner.rule(degree, dim=2)
        for i in range(degree + 1):
            j = degree - i
            exact = factorial(i) * factorial(j) / factorial(degree + 2)
            values = np.prod(points ** np.array([i, j]), axis=1)
            np.testing.assert_allclose(weights @ values, exact, rtol=1e-12)


# --- the reference cell ------------------------------------------------------


def test_normals(side):
    """The normals point out of the cell, and are as long as twice the area of the face."""
    from kernels.weak_symmetry import CORNERS, FACES, faceCorners, outwardNormal

    normal = outwardNormal(side)
    a, b, c = faceCorners(side)
    np.testing.assert_allclose([normal @ (b - a), normal @ (c - a)], 0, atol=1e-15)
    np.testing.assert_allclose(
        np.linalg.norm(normal), np.linalg.norm(np.cross(b - a, c - a))
    )
    (opposite,) = set(range(4)) - set(FACES[side])
    assert normal @ (CORNERS[opposite] - a) < 0


def test_symmetric_map():
    """The matrix of a map of the cells does to the components what F S F^T does."""
    from kernels.weak_symmetry import SYMMETRIC, symmetricMap

    rng = np.random.default_rng(2)
    F = rng.normal(size=(3, 3))
    S = rng.normal(size=(3, 3))
    S = S + S.T
    components = [S[i, j] for i, j in SYMMETRIC]
    mapped = F @ S @ F.T
    np.testing.assert_allclose(
        symmetricMap(F) @ components, [mapped[i, j] for i, j in SYMMETRIC]
    )


# --- the fields --------------------------------------------------------------


def test_count(order, side):
    from kernels.weak_symmetry import fieldCount

    field = fields(order, side)
    assert field.count == fieldCount(order) == {2: 3}.get(order, 3 * order)
    # and they do not depend on each other
    values = field.symmetric.reshape(-1, field.count)
    assert np.linalg.matrix_rank(values, tol=1e-6 * abs(values).max()) == field.count


def test_no_traction_elsewhere(order, side):
    """On the other faces of the cell, the fields have no traction."""
    from kernels import dubiner
    from kernels.weak_symmetry import facePoints, outwardNormal

    field = fields(order, side)
    tau = tensors(field.symmetric, field.antisymmetric)
    points, _ = dubiner.rule(2 * order, dim=2)
    for face in SIDES:
        if face == side:
            continue
        values, _ = dubiner.sample(order, facePoints(face, 0, points))
        t = tractions(tau, outwardNormal(face), values)
        np.testing.assert_allclose(t, 0, atol=1e-11 * abs(tau).max())


def test_tractions_on_the_fault(order, side):
    """On the fault, the tractions are the polynomials of the tables: those of the fields, and those
    that the degrees of freedom lack."""
    from kernels import dubiner
    from kernels.weak_symmetry import facePoints, outwardNormal

    field = fields(order, side)
    points = np.random.default_rng(3).dirichlet(np.ones(3), 30)[:, :2]
    ofFace = dubiner.sampleFace(order - 1, points)
    values, _ = dubiner.sample(order, facePoints(side, 0, points))
    whole = tractions(
        tensors(field.symmetric, field.antisymmetric), outwardNormal(side), values
    )
    held = tractions(
        tensors(field.held),
        outwardNormal(side),
        values[:, : dubiner.count(order - 1)],
    )
    tolerance = 1e-11 * abs(whole).max()
    np.testing.assert_allclose(
        np.einsum("pj,jif->pif", ofFace, field.traction), whole, atol=tolerance
    )
    np.testing.assert_allclose(
        np.einsum("pj,jif->pif", ofFace, field.tractionAbove),
        whole - held,
        atol=tolerance,
    )


def test_what_they_are_for(order, side):
    """Along the edges of the fault face, m.(tau n) takes every polynomial of the degree of the
    cell; in a symmetric tensor it is n.(tau m), which is zero there."""
    from kernels import dubiner
    from kernels.weak_symmetry import (
        CORNERS,
        FACES,
        SYMMETRIC,
        fieldsPerEdge,
        outwardNormal,
    )

    field = fields(order, side)
    tau = tensors(field.symmetric, field.antisymmetric)
    x, weights = np.polynomial.legendre.leggauss(order + 1)
    legendre = np.polynomial.legendre.legvander(x, fieldsPerEdge(order) - 1)
    normal = outwardNormal(side)
    first = 0
    for face in SIDES:
        if face == side:
            continue
        a, b = (CORNERS[c] for c in FACES[side] if c in FACES[face])
        values, _ = dubiner.sample(order, (a + b) / 2 + np.outer(x / 2, b - a))
        taken = np.einsum(
            "i,pif->pf", outwardNormal(face), tractions(tau, normal, values)
        )
        # the moments, as the lowest order takes the constants only
        moments = (legendre * weights[:, None]).T @ taken
        moments /= (weights @ legendre**2)[:, None]
        expected = np.zeros_like(moments)
        expected[:, first : first + len(moments)] = np.eye(len(moments))
        np.testing.assert_allclose(moments, expected, atol=1e-10)
        if order > 2:
            np.testing.assert_allclose(taken, legendre @ expected, atol=1e-10)
        first += len(moments)
    assert first == field.count
    assert len(SYMMETRIC) == field.symmetric.shape[1]


def test_divergence(order, side):
    """The divergence of the fields is of the degree N - 1, and that of the symmetric fields that
    stand in for them in the prediction."""
    from kernels import dubiner

    field = fields(order, side)
    points, weights = dubiner.rule(2 * order)
    values, gradients = dubiner.sample(order, points)
    basis, lower = dubiner.count(order - 1), dubiner.count(order - 2)
    np.testing.assert_allclose(field.mass, weights @ values**2, rtol=1e-12)

    tau = tensors(field.symmetric, field.antisymmetric)
    divergence = np.einsum("plj,ijlf->pif", gradients, tau)
    tolerance = 1e-10 * abs(divergence).max()
    moments = np.einsum("p,pk,pif->kif", weights, values, divergence)
    projected = np.einsum(
        "pk,kif->pif",
        values[:, :lower],
        moments[:lower] / field.mass[:lower, None, None],
    )
    np.testing.assert_allclose(projected, divergence, atol=tolerance)

    standIn = np.einsum("plj,ijlf->pif", gradients[:, :basis], tensors(field.shift))
    np.testing.assert_allclose(standIn, divergence, atol=tolerance)


def test_held_part(order, side):
    """X_i is the projection of S_i on the polynomials of the cell, and W_i has none."""
    from kernels import dubiner

    field = fields(order, side)
    basis = dubiner.count(order - 1)
    np.testing.assert_array_equal(field.held, field.symmetric[:basis])
    np.testing.assert_array_equal(field.antisymmetric[:basis], 0)
    assert abs(field.antisymmetric[basis:]).max() > 0


def test_force(order, side):
    """What the fields do to the momentum is their divergence less their traction on the fault."""
    from kernels import dubiner
    from kernels.weak_symmetry import facePoints

    field = fields(order, side)
    basis = dubiner.count(order - 1)
    points, weights = dubiner.rule(2 * order)
    values, gradients = dubiner.sample(order, points)
    tau = tensors(field.symmetric, field.antisymmetric)
    divergence = np.einsum("plj,ijlf->pif", gradients, tau)
    volume = np.einsum("p,pk,pif->kif", weights, values[:, :basis], divergence)

    points, weights = dubiner.rule(2 * order, dim=2)
    values, _ = dubiner.sample(order - 1, facePoints(side, 0, points))
    traction = np.einsum(
        "pj,jif->pif", dubiner.sampleFace(order - 1, points), field.traction
    )
    surface = np.einsum("p,pk,pif->kif", weights, values, traction)
    np.testing.assert_allclose(
        field.force * field.mass[:basis, None, None],
        volume - surface,
        atol=1e-11 * abs(surface).max(),
    )


def test_sides_alike(order, side):
    """In a regular tetrahedron of a Poisson solid, whose energy chooses the fields, those of all
    sides are the same up to a rotation: their energies are, in a basis of its own for each side.
    """
    from kernels.weak_symmetry import symmetricMap

    regular = np.array(
        [[1, 1 / 2, 1 / 2], [0, np.sqrt(3) / 2, np.sqrt(3) / 6], [0, 0, np.sqrt(6) / 3]]
    )
    K = symmetricMap(regular)
    compliance = np.diag([1.0, 1, 1, 2, 2, 2])
    compliance[:3, :3] -= 1 / 5
    ofS = K.T @ (compliance / 2) @ K
    cofactor = np.linalg.det(regular) * np.linalg.inv(regular).T
    ofW = cofactor.T @ cofactor

    def energies(side):
        field = fields(order, side)
        result = np.einsum(
            "k,kaf,ab,kbg->fg", field.mass, field.symmetric, ofS, field.symmetric
        ) + np.einsum(
            "k,kaf,ab,kbg->fg",
            field.mass,
            field.antisymmetric,
            ofW,
            field.antisymmetric,
        )
        return np.linalg.eigvalsh(result)

    np.testing.assert_allclose(energies(side), energies(0), rtol=1e-9)


# --- the configurations ------------------------------------------------------


def test_names():
    """The names that generate.py declares are those of the kernels, without doubles."""
    from kernels import weak_symmetry

    kernels, tensors = weak_symmetry.kernelNames(), weak_symmetry.tensorNames()
    assert len(set(kernels)) == len(kernels) and len(set(tensors)) == len(tensors)
    assert all(name.startswith("weakSymmetry::") for name in kernels)
    assert all(name.startswith("weakSymmetryFields::") for name in tensors)
    assert "weakSymmetry::gpu_endCorrection" in kernels
    # the outputs run on the host
    assert "weakSymmetry::addTractionAbove" in kernels
    assert "weakSymmetry::gpu_addTractionAbove" not in kernels
