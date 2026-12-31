#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""The stress of rock in balance with its weight in closed form, to hold the one against that a
pre-run of SeisSol finds (seissol --equilibrium).

The pre-run starts from a stress s0 that an easi file gives, and lets the rock move until nothing
moves any more. What it adds is the stress of a displacement u,

    s = s0 + C : grad(u),    div(s - p 1) + rho g = 0,    (s - p 1) n = 0 at the surface,

where p is the pressure in the pores, if the file gives one. Nothing moves across the sides and
the bottom, along which the traction stays the one of s0 (rollers), or nothing moves there at all
(fixed). Three problems of this kind have a solution in closed form.

Layers: the medium, s0 and p depend on the depth below a plane surface only, which may be inclined
if the model repeats itself along it, and with it its sides do not hold anything. Then u depends on
the depth only as well. The traction t on a plane at the depth d carries the weight of all that
lies above it, t = -G M(d) e_z, with the mass M per area, whatever the medium. It has to come from
grad(u) = a n^T: with the matrix A_ik = n_j C_ijkl n_l,

    A a = t + p n - s0 n,    s = s0 + C : (a n^T).

A fluid carries it by its pressure alone.

A load that changes sideways: in a homogeneous isotropic layer of the thickness H on rollers,
between rollers, s0 is P cos(k x) in s_zz, on top of layers as above, where x is the distance to one
of the sides, and k the wave number of a whole number of half waves between them. The part of s0 in
s_zz that changes with the depth is the one of the layers; this one has a traction at the surface
that nothing holds. The stress that takes it away is the one of the Airy function
f = cos(k x) (A cosh(k z) + B k z sinh(k z)), where z is the height above the bottom: s_xx = f_zz,
s_zz = f_xx, s_xz = -f_xz, and s_yy = nu (s_xx + s_zz), as nothing moves along y. With h = k H,

    A = P (sinh h + h cosh h) / (k^2 (h + sinh h cosh h)),
    B = -P sinh h / (k^2 (h + sinh h cosh h)).

A mountain: the surface of a homogeneous isotropic medium between rollers falls from a summit by
b_x |x - x_0| + b_y |y - y_0|. If every column carries its own weight, i.e. s_zz is -rho g times the
depth below the surface right above, and there is no other stress, then nothing is missing inside,
nor at the surface, whatever its slope is. That is what the pre-run finds from an s0 that differs
from it by C : (e_z e_z^T) times a function of the height, as the rock then has moved up and down
only, and by the same everywhere at one height. On its way there, it moves in all directions. In
front of the rollers, which are planes of symmetry, the foot of a flank is the ground of a valley,
an edge of more than 180 degrees, where the stress is singular meanwhile. The cells around keep a
part of what they cannot hold of it, which falls neither with their order nor with their size.

The coordinates are those of the mesh, a tension is positive, and stresses are arrays with the
components in the order xx, yy, zz, xy, yz, xz.
"""

import argparse
import math
import sys

import numpy as np

COMPONENTS = ("xx", "yy", "zz", "xy", "yz", "xz")
# the entries of the tensor that they stand for
PAIRS = ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2))
# the entries that the numbers 1 to 6 of Voigt's notation stand for, as in c11 to c66
VOIGT = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))

# how far a problem may be from one that has a solution here
EXACT = 1e-9


class NoSolution(ValueError):
    """The problem is none of those with a solution here."""


def tensor(stress):
    """The symmetric tensor of the six components `stress`."""
    result = np.zeros((3, 3))
    for (i, j), value in zip(PAIRS, stress):
        result[i, j] = result[j, i] = value
    return result


def components(matrix):
    """The six components of a symmetric tensor."""
    return np.array([matrix[i, j] for i, j in PAIRS])


def stiffness(medium):
    """The stiffness C_ijkl of a medium, given by mu and lambda or by c11 to c66."""
    result = np.zeros((3, 3, 3, 3))
    if "c11" in medium:
        for row, (i, j) in enumerate(VOIGT):
            for column, (k, m) in enumerate(VOIGT):
                first, second = sorted((row + 1, column + 1))
                value = float(medium[f"c{first}{second}"])
                for a, b in ((i, j), (j, i)):
                    for c, d in ((k, m), (m, k)):
                        result[a, b, c, d] = value
        return result
    one = np.eye(3)
    mu, lam = float(medium["mu"]), float(medium["lambda"])
    result += lam * np.einsum("ij,kl->ijkl", one, one)
    result += mu * np.einsum("ik,jl->ijkl", one, one)
    result += mu * np.einsum("il,jk->ijkl", one, one)
    return result


def is_fluid(medium):
    """Whether a medium has no shear stress."""
    return "c11" not in medium and float(medium.get("mu", 0.0)) == 0.0


class Layer:
    """One of the layers under the surface, from the depth `top` on, and `over` it the mass per
    area of all that lies above."""

    def __init__(self, medium, top, thickness, over):
        self.density = float(medium["rho"])
        self.fluid = is_fluid(medium)
        self.stiffness = None if self.fluid else stiffness(medium)
        self.top = top
        self.bottom = top + thickness
        self.over = over

    def mass(self, depth):
        """The mass per area of all that lies above the depth `depth` in this layer."""
        return self.over + self.density * (depth - self.top)


class Layers:
    """Layers under a plane surface through the point `surface` with the normal `normal`: the
    media `media`, from the top down, each with its thickness. The numbers of the mesh groups of
    the layers are `groups`."""

    def __init__(self, surface, normal, media, gravity):
        self.surface = np.asarray(surface, dtype=float)
        self.normal = np.asarray(normal, dtype=float)
        self.weight = np.array([0.0, 0.0, -gravity])
        self.layers = {}
        depth = 0.0
        over = 0.0
        for group, medium, thickness in media:
            layer = Layer(medium, depth, thickness, over)
            over = layer.mass(layer.bottom)
            depth = layer.bottom
            self.layers[group] = layer

    def depth(self, point):
        """How far a point is below the surface."""
        return float(np.dot(self.surface - point, self.normal))

    def traction(self, point, group):
        """What the layer `group` has to carry on a plane along the surface through `point`."""
        return self.weight * self.layers[group].mass(self.depth(point))

    def motion(self, point, group, given, pressure=0.0):
        """How far the rock moves against the one below it, the vector `a` of the description, if
        its stress was `given` and the pressure in its pores is `pressure`."""
        layer = self.layers[group]
        across = np.einsum("j,ijkl,l->ik", self.normal, layer.stiffness, self.normal)
        lacking = self.traction(point, group) + pressure * self.normal
        lacking = lacking - tensor(given) @ self.normal
        return np.linalg.solve(across, lacking)

    def stress(self, point, group, given, pressure=0.0):
        """The stress in balance."""
        layer = self.layers[group]
        if layer.fluid:
            traction = self.traction(point, group)
            inside = float(np.dot(traction, self.normal))
            if np.linalg.norm(traction - inside * self.normal) > EXACT * abs(inside):
                raise NoSolution("a fluid flows down a slope")
            return np.array([inside, inside, inside, 0.0, 0.0, 0.0])
        slope = np.outer(self.motion(point, group, given, pressure), self.normal)
        added = np.einsum("ijkl,kl->ij", layer.stiffness, slope)
        return np.asarray(given, dtype=float) + components(added)


class Mountain(Layers):
    """A mountain of the medium `medium` in the mesh group `group`, whose surface falls by `falls`
    per length along x and y from its summit at `summit`; it reaches down to `thickness` below it.
    """

    def __init__(self, summit, falls, group, medium, thickness, gravity):
        super().__init__(summit, [0.0, 0.0, 1.0], [(group, medium, thickness)], gravity)
        self.falls = np.asarray(falls, dtype=float)

    def depth(self, point):
        """How far a point is below the surface right above it."""
        fallen = np.dot(self.falls, np.abs(self.surface[:2] - np.asarray(point)[:2]))
        return super().depth(point) - float(fallen)


class SidewaysLoad:
    """What a vertical stress `amplitude` cos(`number` (x - `side`)) before leaves behind in a
    homogeneous layer of the thickness `thickness` with the Poisson's ratio `ratio`, on rollers, and
    between those at `side` and at the other end. The places may be arrays."""

    def __init__(self, amplitude, number, side, thickness, ratio):
        self.amplitude = amplitude
        self.number = number
        self.side = side
        self.ratio = ratio
        reach = number * thickness
        scale = number**2 * (reach + math.sinh(reach) * math.cosh(reach))
        self.even = amplitude * (math.sinh(reach) + reach * math.cosh(reach)) / scale
        self.odd = -amplitude * math.sinh(reach) / scale

    def added(self, x, height):
        """The stress that the pre-run adds, at the height `height` above the bottom."""
        k = self.number
        along = k * (np.asarray(x, dtype=float) - self.side)
        up = k * np.asarray(height, dtype=float)
        sinh, cosh = np.sinh(up), np.cosh(up)
        # f and its derivatives by z, each without its factor cos(k x)
        value = self.even * cosh + self.odd * up * sinh
        first = k * (self.even * sinh + self.odd * (sinh + up * cosh))
        second = k**2 * (self.even * cosh + self.odd * (2.0 * cosh + up * sinh))
        s_xx = second * np.cos(along)
        s_zz = -(k**2) * value * np.cos(along)
        s_xz = k * first * np.sin(along)
        none = np.zeros_like(s_xx)
        return np.array([s_xx, self.ratio * (s_xx + s_zz), s_zz, none, none, s_xz])

    def before(self, x):
        """The stress before."""
        s_zz = self.amplitude * np.cos(
            self.number * (np.asarray(x, dtype=float) - self.side)
        )
        none = np.zeros_like(s_zz)
        return np.array([none, none, s_zz, none, none, none])

    def stress(self, x, height):
        """The stress left."""
        return self.before(x) + self.added(x, height)


# --------------------------------------------------------------------------
# the file of a pre-run
# --------------------------------------------------------------------------


def _jacobi(n, a, b, x, y):
    """y^n P_n^(a, b)(x / y), with the Jacobi polynomial P_n^(a, b)."""
    before, now = np.ones_like(x), 0.5 * (a - b) * y + (1.0 + 0.5 * (a + b)) * x
    if n == 0:
        return before
    for m in range(2, n + 1):
        c = 2.0 * m + a + b
        following = (c - 1.0) * ((a * a - b * b) * y + c * (c - 2.0) * x) * now
        following -= 2.0 * (m + a - 1.0) * (m + b - 1.0) * c * y * y * before
        before, now = now, following / (2.0 * m * (m + a + b) * (c - 2.0))
    return now


def basis(order, points):
    """The orthogonal basis functions of SeisSol of the order `order`, whose degree is lower by
    one, at the points `points` of the reference cell: an array (point, function).

    The numbers (i, j, k) of a function are the degrees of its Jacobi polynomials; the functions
    come by their degree i + j + k, then by k, then by j.
    """
    xi, eta, zeta = np.asarray(points, dtype=float).T
    functions = []
    for degree in range(order):
        for k in range(degree + 1):
            for j in range(degree - k + 1):
                i = degree - j - k
                value = _jacobi(i, 0, 0, 2.0 * xi - 1.0 + eta + zeta, 1.0 - eta - zeta)
                value = value * _jacobi(
                    j, 2 * i + 1, 0, 2.0 * eta - 1.0 + zeta, 1.0 - zeta
                )
                value = value * _jacobi(
                    k, 2 * (i + j) + 2, 0, 2.0 * zeta - 1.0, np.ones_like(zeta)
                )
                functions.append(value)
    return np.array(functions).T


def rule(count):
    """The points and the weights of a quadrature on the reference cell: a Gauss rule of `count`
    points per direction on the cube, collapsed onto the cell."""
    nodes, weights = np.polynomial.legendre.leggauss(count)
    nodes, weights = 0.5 * (nodes + 1.0), 0.5 * weights
    a, b, c = (grid.ravel() for grid in np.meshgrid(nodes, nodes, nodes, indexing="ij"))
    volumes = np.einsum("i,j,k->ijk", weights, weights, weights).ravel()
    points = np.column_stack([a * (1.0 - b) * (1.0 - c), b * (1.0 - c), c])
    return points, volumes * (1.0 - b) * (1.0 - c) ** 2


# where to look at a cell, in its reference coordinates: at its corners, the middles of its edges
# and its center
_CORNERS = np.array(
    [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
)
SAMPLES = np.array(
    [
        *_CORNERS,
        *(0.5 * (_CORNERS[i] + _CORNERS[j]) for i in range(4) for j in range(i)),
        _CORNERS.mean(axis=0),
    ]
)


class Found:
    """The stress that a pre-run found, from its file, at SAMPLES in every cell."""

    def __init__(self, path):
        import h5py

        with h5py.File(path, "r") as file:
            self.attributes = {name: value.item() for name, value in file.attrs.items()}
            corners = np.array(file["corners"]).reshape(-1, 4, 3)
            stress = np.array(file["stress"], dtype=float).reshape(len(corners), 6, -1)
            pressure = None
            if "pressure" in file:
                pressure = np.array(file["pressure"], dtype=float)
        self.order = int(self.attributes["order"])
        functions = basis(self.order, SAMPLES)
        self.corners = corners
        # (cell, sample, x y z), (cell, sample, component) and (cell, sample)
        self.points = self.places(SAMPLES)
        self.stress = np.einsum("pf,cif->cpi", functions, stress)
        self.pressure = None
        if pressure is not None:
            self.pressure = np.einsum("pf,cf->cp", functions, pressure)

    def places(self, points):
        """Where the points `points` of the reference cell are in every cell: (cell, point, x y z)."""
        weights = np.column_stack([1.0 - points.sum(axis=1), points])
        return np.einsum("pv,cvd->cpd", weights, self.corners)


# --------------------------------------------------------------------------
# the problem of a case
# --------------------------------------------------------------------------


def groups_of_layers(corners, groups, normal):
    """The mesh groups of all cells with the corners `corners`: `groups` for the first ones, which
    the mesh has, and for those behind them, which SeisSol made in front of its boundary, the group
    of the layer that they go on with."""
    heights = np.einsum("cvd,d->cv", corners, normal)
    mesh = heights[: len(groups)]
    lower = {int(group): mesh[groups == group].min() for group in np.unique(groups)}
    centers = np.maximum(heights[len(groups) :].mean(axis=1), mesh.min())
    made = [
        max((bound, group) for group, bound in lower.items() if bound <= center)[1]
        for center in centers
    ]
    return np.concatenate([groups, np.array(made, dtype=groups.dtype)])


class Problem:
    """What the pre-run of a case has to find, by what the case gives it: the media and the stress
    before as functions of a point and its mesh group, the cells of the mesh and their groups.

    `normal` is the one of the surface, `periodic` says whether the model repeats itself along it,
    and `fixed` whether its sides and its bottom hold it completely. Below the height `bottom`,
    SeisSol made the cells: they have the media and the stress at this height, and their own weight.
    `falls` are those of a mountain, if the surface is one (see Mountain).
    """

    def __init__(
        self,
        media,
        before,
        corners,
        groups,
        gravity,
        normal,
        periodic,
        fixed,
        bottom,
        falls=(),
    ):
        self.before = before
        self.bottom = bottom
        normal = np.asarray(normal, dtype=float)
        heights = np.einsum("cvd,d->cv", corners, normal)
        self.surface = heights.max() * normal
        self.thickness = float(heights.max() - heights.min())
        self.fixed = fixed
        self.periodic = periodic
        # the layers, from the top down: each mesh group is one
        spans = sorted(
            (
                (
                    heights[groups == group].min(),
                    heights[groups == group].max(),
                    int(group),
                )
                for group in np.unique(groups)
            ),
            reverse=True,
        )
        for (lower, _, over), (_, upper, below) in zip(spans, spans[1:]):
            if abs(lower - upper) > EXACT * self.thickness:
                raise NoSolution(
                    f"the mesh groups {over} and {below} are not two layers"
                )
        if len(falls) > 0:
            group = spans[0][2]
            if len(spans) != 1 or fixed or periodic or "mu" not in media(group):
                raise NoSolution("a mountain needs one isotropic medium on rollers")
            places = corners.reshape(-1, 3)
            summit = places[np.argmax(places[:, 2])]
            self.layers = Mountain(
                summit, falls, group, media(group), self.thickness, gravity
            )
        else:
            self.layers = Layers(
                self.surface,
                normal,
                [(group, media(group), upper - lower) for lower, upper, group in spans],
                gravity,
            )
        self.load = self._sideways_load(corners, spans, media)

    def _given(self, point, group):
        """The stress before and the pressure in the pores at a point."""
        below = max(0.0, self.bottom - float(np.dot(point, self.layers.normal)))
        values = self.before(point + below * self.layers.normal, group)
        stress = np.array([float(values[f"s_{name}"]) for name in COMPONENTS])
        stress[:3] += self.layers.layers[group].density * self.layers.weight[2] * below
        return stress, float(values.get("p", 0.0))

    def _sideways_load(self, corners, spans, media):
        """The part of the stress before that changes sideways, if there is any."""
        low, high = corners.min(axis=(0, 1)), corners.max(axis=(0, 1))
        group = spans[0][2]
        places = np.linspace(low[0], high[0], 65)
        point = self.surface - 0.25 * self.thickness * self.layers.normal
        vertical = np.array(
            [self._given(np.array([x, *point[1:]]), group)[0][2] for x in places]
        )
        if (
            np.ptp(vertical) == 0.0
            or self.layers.normal[2] != 1.0
            or isinstance(self.layers, Mountain)
        ):
            # (on a slope, it changes with x as the depth does)
            return None
        amplitude = 0.5 * np.ptp(vertical)
        for half_waves in range(1, 9):
            number = math.pi * half_waves / (high[0] - low[0])
            shape = np.cos(number * (places - low[0]))
            sign = math.copysign(1.0, float(np.dot(vertical - vertical.mean(), shape)))
            if np.max(np.abs(vertical - sign * amplitude * shape)) < 1e-6 * amplitude:
                break
        else:
            raise NoSolution("the stress before is no cosine along x")
        if len(spans) != 1 or self.periodic or self.fixed or "mu" not in media(group):
            raise NoSolution(
                "a load that changes sideways needs one isotropic layer on rollers"
            )
        medium = media(group)
        ratio = float(medium["lambda"]) / (
            2.0 * (float(medium["lambda"]) + float(medium["mu"]))
        )
        return SidewaysLoad(sign * amplitude, number, low[0], self.thickness, ratio)

    def _check(self, point, group, given, pressure):
        """Whether the walls let the rock move as the solution has it."""
        layer = self.layers.layers[group]
        if layer.fluid:
            return
        normal = self.layers.normal
        moved = self.layers.motion(point, group, given, pressure)
        if isinstance(self.layers, Mountain):
            self._check_mountain(point, group, given, pressure, moved)
        along = moved - np.dot(moved, normal) * normal
        if np.linalg.norm(along) <= EXACT * np.linalg.norm(moved):
            return
        if not self.periodic:
            raise NoSolution(
                "the rock moves along the surface, against the sides of the model"
            )
        if not self.fixed:
            raise NoSolution("the rock slides along the bottom, which does not hold it")

    def _check_mountain(self, point, group, given, pressure, moved):
        """Whether the rock under a mountain moves by `moved` everywhere at the height of the
        point, and leaves its columns no stress but the one of their weight."""
        inside = np.array([*self.layers.surface[:2], point[2]])
        there = self.layers.motion(inside, group, *self._given(inside, group))
        if np.linalg.norm(moved - there) > EXACT * np.linalg.norm(there):
            raise NoSolution("the columns of the mountain do not move alike")
        left = tensor(self.layers.stress(point, group, given, pressure))
        left[2, 2] = 0.0
        weight = self.layers.weight[2] * self.layers.layers[group].mass(self.thickness)
        if np.max(np.abs(left)) > EXACT * abs(weight) or pressure != 0.0:
            raise NoSolution("the columns of the mountain push each other")

    def expected(self, point, group):
        """The stress in balance and the pressure in the pores at a point."""
        given, pressure = self._given(point, group)
        changing = np.zeros(6)
        if self.load is not None:
            height = self.thickness - self.layers.depth(point)
            changing = self.load.stress(point[0], height)
            given = given - self.load.before(point[0])
        self._check(point, group, given, pressure)
        return self.layers.stress(point, group, given, pressure) + changing, pressure

    def deviations(self, found, groups):
        """The largest deviation of the stress `found` from the one in balance, and of its
        pressure from the one given, each relative to the largest stress; and this stress. Under a
        mountain, the deviation of the stress that half of the cells do not exceed as well.
        """
        largest = 0.0
        stress = np.zeros(len(groups))
        pressure = 0.0
        for cell, group in enumerate(groups):
            for sample, point in enumerate(found.points[cell]):
                exact, inside = self.expected(point, int(group))
                largest = max(largest, float(np.max(np.abs(exact))))
                error = np.max(np.abs(found.stress[cell, sample] - exact))
                stress[cell] = max(stress[cell], error)
                if found.pressure is not None:
                    pressure = max(pressure, abs(found.pressure[cell, sample] - inside))
                elif inside != 0.0:
                    raise NoSolution("the file has no pressure, but the case gives one")
        result = {"stress": float(stress.max()) / largest}
        if isinstance(self.layers, Mountain):
            result["stress-median"] = float(np.median(stress)) / largest
        if found.pressure is not None:
            result["pressure"] = float(pressure) / largest
        return result, largest

    def beyond_polynomials(self, found):
        """How far the polynomials of the cells stay away from the stress in balance: the largest
        deviation of its projection onto them, at the same points as in `deviations`."""
        if self.load is None:
            # it is linear in every layer
            return 0.0

        def exact(points):
            places = found.places(points)
            heights = self.thickness - np.einsum(
                "cpd,d->cp", self.surface - places, self.layers.normal
            )
            return self.load.stress(places[..., 0], heights)

        points, volumes = rule(found.order + 3)
        functions = basis(found.order, points)
        squares = np.einsum("p,pf,pf->f", volumes, functions, functions)
        projection = np.einsum("p,pf,f->fp", volumes, functions, 1.0 / squares)
        coefficients = np.einsum("fp,icp->icf", projection, exact(points))
        projected = np.einsum("pf,icf->icp", basis(found.order, SAMPLES), coefficients)
        return float(np.max(np.abs(projected - exact(SAMPLES))))


# --------------------------------------------------------------------------
# self-test
# --------------------------------------------------------------------------


def _test_basis():
    """The basis functions of the first degree in closed form, and all of them orthogonal."""
    xi, eta, zeta = SAMPLES.T
    linear = basis(2, SAMPLES)
    expected = [
        np.ones_like(xi),
        2.0 * xi - 1.0 + eta + zeta,
        3.0 * eta - 1.0 + zeta,
        4.0 * zeta - 1.0,
    ]
    assert np.allclose(linear, np.array(expected).T, atol=1e-14)

    points, volumes = rule(8)
    assert np.isclose(volumes.sum(), 1.0 / 6.0)
    functions = basis(5, points)
    products = np.einsum("p,pi,pj->ij", volumes, functions, functions)
    assert np.allclose(products, np.diag(np.diag(products)), atol=1e-13)
    assert np.all(np.diag(products) > 1e-6)


def _test_layers():
    """Flat and inclined layers against what the books have, and against the balance itself."""
    gravity = 9.81
    media = [
        (4, {"rho": 1000.0, "mu": 0.0, "lambda": 2.25e9}, 10.0),
        (2, {"rho": 2400.0, "mu": 1.0e10, "lambda": 2.0e10}, 20.0),
        (1, {"rho": 2700.0, "mu": 3.0e10, "lambda": 3.0e10}, 30.0),
    ]
    flat = Layers([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], media, gravity)
    water = flat.stress([3.0, 1.0, -1.0], 4, np.zeros(6))
    assert np.allclose(water, [-6000.0 * gravity] * 3 + [0.0] * 3)
    # the horizontal stresses take lambda / (lambda + 2 mu) of what the vertical one lacks
    point = [0.0, 0.0, -40.0]
    given = np.array([-2.0e5, -3.0e5, -5.0e5, 7.0e4, 0.0, 0.0])
    weight = -gravity * (1000.0 * 10.0 + 2400.0 * 20.0 + 2700.0 * 15.0)
    third = (weight + 5.0e5) / 3.0
    stress = flat.stress(point, 1, given)
    assert np.allclose(
        stress, [-2.0e5 + third, -3.0e5 + third, weight, 7.0e4, 0.0, 0.0]
    )
    # a pressure in the pores takes its part of the weight
    stress = flat.stress(point, 1, given, 1.0e5)
    assert np.allclose(stress[2], weight + 1.0e5)

    # a slope: the shear stress along it carries the part of the weight that pulls down it
    angle = math.radians(20.0)
    normal = np.array([math.sin(angle), 0.0, math.cos(angle)])
    down = np.array([math.cos(angle), 0.0, -math.sin(angle)])
    slope = Layers(np.zeros(3), normal, [(1, media[2][1], 50.0)], gravity)
    stress = tensor(slope.stress(-12.0 * normal + 4.0 * down, 1, np.zeros(6)))
    pull = 2700.0 * gravity * 12.0
    assert np.isclose(normal @ stress @ normal, -pull * math.cos(angle))
    assert np.isclose(down @ stress @ normal, pull * math.sin(angle))

    # any medium, against the balance by differences: the forces on a slab, and a stress that
    # comes from a motion along the depth only
    stiff = {f"c{i}{j}": 0.0 for i in range(1, 7) for j in range(i, 7)}
    for i, values in enumerate(
        (
            (9.0, 2.1, 3.2, 0.4, 0.5, 0.6),
            (8.0, 2.7, 0.3, 0.2, 0.4),
            (7.0, 0.5, 0.7, 0.1),
            (3.0, 0.2, 0.3),
            (2.5, 0.1),
            (2.8,),
        )
    ):
        for j, value in enumerate(values):
            stiff[f"c{i + 1}{i + j + 1}"] = value * 1e10
    stiff["rho"] = 2600.0
    tilted = Layers(np.zeros(3), normal, [(1, stiff, 50.0)], gravity)
    before = np.array([1.0e5, -2.0e5, -4.0e5, 3.0e4, -5.0e4, 6.0e4])
    upper = tensor(tilted.stress(-10.0 * normal, 1, before))
    lower = tensor(tilted.stress(-11.0 * normal, 1, before))
    assert np.allclose((upper - lower) @ normal, [0.0, 0.0, 2600.0 * gravity])
    motion = tilted.motion(-10.0 * normal, 1, before)
    strain = 0.5 * (np.outer(motion, normal) + np.outer(normal, motion))
    assert np.allclose(
        np.einsum("ijkl,kl", stiffness(stiff), strain), upper - tensor(before)
    )


def _test_sideways_load():
    """The load that changes sideways: its balance, its walls and its motion, by differences."""
    width, thickness, ratio, mu = 100.0, 60.0, 0.22, 1.0
    number = math.pi / width
    side = -20.0
    load = SidewaysLoad(3.0, number, side, thickness, ratio)
    step = 1e-3

    def slope(x, z, component, axis):
        shift = (step, 0.0) if axis == "x" else (0.0, step)
        ahead = load.stress(x + shift[0], z + shift[1])[component]
        behind = load.stress(x - shift[0], z - shift[1])[component]
        return (ahead - behind) / (2.0 * step)

    def strain(x, z):
        added = load.added(x, z)
        mean = ratio / (1.0 + ratio) * (added[0] + added[1] + added[2])
        return (added - np.array([mean, mean, mean, 0.0, 0.0, 0.0])) / (2.0 * mu)

    xx, yy, zz, _, _, xz = range(6)
    for x in (side + 3.0, side + 21.0, side + 47.0):
        for z in (4.0, 31.0, 55.0):
            assert abs(slope(x, z, xx, "x") + slope(x, z, xz, "z")) < 1e-6
            assert abs(slope(x, z, xz, "x") + slope(x, z, zz, "z")) < 1e-6
            assert abs(strain(x, z)[yy]) < 1e-15
            # the strains fit together to a displacement
            wide = 0.05
            second = (strain(x, z + wide)[xx] - 2.0 * strain(x, z)[xx]) / wide**2
            second += strain(x, z - wide)[xx] / wide**2
            second += (strain(x + wide, z)[zz] - 2.0 * strain(x, z)[zz]) / wide**2
            second += strain(x - wide, z)[zz] / wide**2
            mixed = strain(x + wide, z + wide)[xz] - strain(x + wide, z - wide)[xz]
            mixed += strain(x - wide, z - wide)[xz] - strain(x - wide, z + wide)[xz]
            assert abs(second - 2.0 * mixed / (4.0 * wide**2)) < 1e-7
        surface = load.stress(x, thickness)
        assert abs(surface[zz]) < 1e-12 and abs(surface[xz]) < 1e-12
        # nothing shears at the bottom
        assert abs(load.stress(x, 0.0)[xz]) < 1e-12
    for x in (side, side + width):
        assert abs(load.stress(x, 20.0)[xz]) < 1e-12
    # the sides stay where they are: the strain along x adds up to nothing between them
    places = side + (np.arange(200) + 0.5) * width / 200
    assert abs(np.mean([strain(x, 25.0)[xx] for x in places])) < 1e-12
    # many places at once
    assert np.allclose(load.stress(places, 25.0)[:, 7], load.stress(places[7], 25.0))


def _test_mountain():
    """The columns under a mountain: their balance by differences, and nothing at the surface."""
    gravity = 9.81
    medium = {"rho": 2700.0, "mu": 2.5e10, "lambda": 3.0e10}
    falls = np.array([0.5, 0.25])
    summit = np.array([-10.0, 20.0, 0.0])
    mountain = Mountain(summit, falls, 1, medium, 90.0, gravity)
    share = 3.0 / 8.0

    def lacks(height):
        # what the vertical stress lacks, a function of the height
        return -2.0e5 + 3000.0 * height

    def surface(x, y):
        return summit[2] - falls @ np.abs(np.array([x, y]) - summit[:2])

    def stress(point):
        weight = -2700.0 * gravity * (surface(*point[:2]) - point[2])
        lacking = lacks(point[2])
        before = [-share * lacking, -share * lacking, weight - lacking, 0.0, 0.0, 0.0]
        return tensor(mountain.stress(point, 1, before))

    step = 1e-2
    for place in ((-31.0, 12.0), (4.0, 33.0), (17.0, -8.0)):
        point = np.array([*place, surface(*place) - 13.0])
        change = sum(
            (stress(point + step * one) - stress(point - step * one)) @ one
            for one in np.eye(3)
        )
        balance = change / (2.0 * step) - np.array([0.0, 0.0, 2700.0 * gravity])
        assert np.max(np.abs(balance)) < 1e-5
        assert np.isclose(stress(point)[2, 2], -2700.0 * gravity * 13.0)
        assert np.max(np.abs(stress(np.array([*place, surface(*place)])))) < 1e-6


def _command_self_test(_args):
    """Holds the solutions against closed forms and against the equations they solve."""
    for test in (_test_basis, _test_layers, _test_sideways_load, _test_mountain):
        test()
        print(f"{test.__name__.strip('_')}: passed")
    return 0


def main(argv=None):
    """Reads the command line."""
    parser = argparse.ArgumentParser(
        description="the stress of rock in balance with its weight"
    )
    commands = parser.add_subparsers(dest="command", required=True)
    self_test = commands.add_parser("self-test", help="check the solutions themselves")
    self_test.set_defaults(func=_command_self_test)
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
