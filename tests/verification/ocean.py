# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""A free oscillation of an ocean on a sphere under its surface with gravity.

This is the exact solution of the cases with the initial condition
Ocean_sphere, which SeisSol evaluates as well (physics::SphericalOcean), here
found in another way. The ocean, of the density rho and the speed of sound c,
lies on a rigid sphere, its surface has the distance R from the center, and
gravity points there. The pressure and the velocity are

    p = P(r) S sin(omega t),    v = grad(P S) cos(omega t) / (rho omega),

with S = sin(b) cos(b)^3 sin(3 a), scaled to one at its largest, a spherical
harmonic of degree four in the longitude a and the latitude b: the axis is y,
and a = 0 lies in the direction z. They solve the wave equation where

    P'' + 2 P' / r + (omega^2 / c^2 - 20 / r^2) P = 0,

and P' = 0 at the bottom, through which nothing flows. The surface carries the
pressure rho g of its displacement: omega^2 P = g P' there. That is an
eigenvalue problem for omega^2, of which the smallest one belongs to the
gravity mode. It is solved by collocation at Chebyshev points along the
radius, where SeisSol takes spherical Bessel functions and searches omega.

Nothing flows through the meridians a = +-30 degrees and the parallels
b = +-30 degrees either, so that the part of the ocean between them, on which
the cases compute (layer192-sphere in minimesh.py), has rigid walls there.
"""

import math

import numpy as np

# the half of the width of the ocean in longitude and in latitude
EXTENT = math.pi / 6
# the largest value of sin(b) cos(b)^3
_LARGEST = 3.0 * math.sqrt(3.0) / 16.0


class Ocean:
    """An ocean of the depth `depth`, whose surface has the distance `radius`
    from `center`, of a fluid of the density `density` and the bulk modulus
    `modulus`, under the gravitational acceleration `gravity`; `pressure` is
    the largest pressure at its surface."""

    def __init__(
        self, center, radius, depth, density, modulus, gravity, pressure, count=32
    ):
        if not 0.0 < depth < radius:
            raise ValueError(f"no ocean of the depth {depth} on a radius of {radius}")
        self.center = np.asarray(center, dtype=float)
        self.radius = radius
        self.depth = depth
        self.density = density
        self.modulus = modulus
        self.gravity = gravity

        # the points from the surface down to the bottom, and the matrix that
        # takes the values of a polynomial there to those of its derivative
        points = np.cos(np.pi * np.arange(count) / (count - 1))
        vandermonde = np.polynomial.chebyshev.chebvander(points, count - 1)
        slopes = np.polynomial.chebyshev.chebder(np.eye(count), axis=0)
        slope = (
            np.polynomial.chebyshev.chebvander(points, count - 2)
            @ slopes
            @ np.linalg.inv(vandermonde)
            * (2.0 / depth)
        )
        r = radius - 0.5 * depth * (1.0 - points)
        # operator P = omega^2 weight P
        operator = -(modulus / density) * (
            slope @ slope + np.diag(2.0 / r) @ slope - np.diag(20.0 / r**2)
        )
        weight = np.eye(count)
        operator[0] = gravity * slope[0]
        operator[-1] = slope[-1]
        weight[-1] = 0.0
        # the inverse of omega^2, since `weight` has none
        values, vectors = np.linalg.eig(np.linalg.solve(operator, weight))
        lowest = np.argmax(values.real)
        self.frequency = 1.0 / math.sqrt(values[lowest].real)
        mode = vectors[:, lowest].real
        self._radial = np.linalg.solve(vandermonde, pressure / mode[0] * mode)
        self._slope = np.polynomial.chebyshev.chebder(self._radial) * (2.0 / depth)

    def _mode(self, r, longitude, latitude):
        """P S, and its gradient along the radius, the longitude and the
        latitude, at points in spherical coordinates."""
        s = 1.0 - 2.0 * (self.radius - np.asarray(r)) / self.depth
        value = np.polynomial.chebyshev.chebval(s, self._radial)
        slope = np.polynomial.chebyshev.chebval(s, self._slope)
        sine, cosine = np.sin(latitude), np.cos(latitude)
        wave = np.sin(3.0 * longitude) / _LARGEST
        harmonic = sine * cosine**3 * wave
        return value * harmonic, (
            slope * harmonic,
            value / r * 3.0 * sine * cosine**2 * np.cos(3.0 * longitude) / _LARGEST,
            value / r * cosine**2 * (cosine**2 - 3.0 * sine**2) * wave,
        )

    def pressure(self, point, times):
        """The pressure at a point over the times `times`."""
        mode, _ = self._mode(*self._spherical(point)[0])
        return mode * np.sin(self.frequency * np.asarray(times))

    def velocity(self, point, times):
        """The velocity at a point, its three components over the times."""
        coordinates, directions = self._spherical(point)
        _, gradient = self._mode(*coordinates)
        amplitude = directions.T @ np.array(gradient) / (self.density * self.frequency)
        return np.outer(amplitude, np.cos(self.frequency * np.asarray(times)))

    def _spherical(self, point):
        """The radius, the longitude and the latitude of a point, and the
        directions in which they grow, one per row."""
        x, y, z = np.asarray(point, dtype=float) - self.center
        r = math.sqrt(x * x + y * y + z * z)
        a, b = math.atan2(x, z), math.asin(y / r)
        return (r, a, b), np.array(
            [
                [math.cos(b) * math.sin(a), math.sin(b), math.cos(b) * math.cos(a)],
                [math.cos(a), 0.0, -math.sin(a)],
                [-math.sin(b) * math.sin(a), math.cos(b), -math.sin(b) * math.cos(a)],
            ]
        )

    def energies(self, times):
        """The kinetic energy and the one of the compression of the part of the
        ocean within EXTENT, and the one of its displaced surface, over the
        times `times`."""
        points, weights = np.polynomial.legendre.leggauss(24)
        r = self.radius - 0.5 * self.depth * (1.0 - points)
        a, b = EXTENT * points, EXTENT * points
        grid = np.meshgrid(r, a, b, indexing="ij")
        areas = np.einsum("j,k->jk", EXTENT * weights, EXTENT * weights * np.cos(b))
        volumes = np.einsum("i,jk->ijk", 0.5 * self.depth * weights * r**2, areas)
        mode, gradient = self._mode(*grid)
        surface, _ = self._mode(self.radius, *np.meshgrid(a, b, indexing="ij"))
        kinetic = np.sum(volumes * sum(part**2 for part in gradient)) / (
            2.0 * self.density * self.frequency**2
        )
        potential = np.sum(volumes * mode**2) / (2.0 * self.modulus)
        gravitational = (
            self.radius**2
            * np.sum(areas * surface**2)
            / (2.0 * self.density * self.gravity)
        )
        phase = self.frequency * np.asarray(times)
        return {
            "kinetic": kinetic * np.cos(phase) ** 2,
            "potential": potential * np.sin(phase) ** 2,
            "gravitational": gravitational * np.sin(phase) ** 2,
        }


# --------------------------------------------------------------------------
# self-test
# --------------------------------------------------------------------------


def self_test():
    """Checks the solution against its equations and conditions; returns the failed
    checks."""
    failures = []

    def check(name, value, limit):
        ok = value <= limit
        print(f"[{'ok' if ok else 'FAILED'}] {name}: {value:.3g} (<= {limit:.3g})")
        if not ok:
            failures.append(name)

    ocean = Ocean(
        center=(3.0, -2.0, -90.0),
        radius=95.0,
        depth=40.0,
        density=2500.0,
        modulus=4.0e10,
        gravity=1.0e6,
        pressure=1.0e6,
    )
    period = 2.0 * math.pi / ocean.frequency

    # energy only passes from one form to another, which holds for the exact
    # frequency and with rigid walls
    energies = ocean.energies(period * np.array([0.0, 0.07, 0.25]))
    total = sum(energies.values())
    check("the energy over a period", np.ptp(total) / total[0], 1e-11)

    # the wave equation, by differences
    times = np.array([0.17 * period])
    space, instant = 1e-2, 1e-5 * period
    around = np.array([-instant, instant]) + times
    scale = {"force": 0.0, "compression": 0.0}
    worst = dict(scale)
    for r, a, b in ((57.0, 0.2, 0.1), (71.0, -0.4, 0.3), (88.0, 0.5, -0.45)):
        point = ocean.center + r * np.array(
            [math.cos(b) * math.sin(a), math.sin(b), math.cos(b) * math.cos(a)]
        )
        gradient, divergence = np.zeros(3), 0.0
        for d, step in enumerate(space * np.eye(3)):
            gradient[d] = (
                ocean.pressure(point + step, times)
                - ocean.pressure(point - step, times)
            )[0] / (2.0 * space)
            divergence += (
                ocean.velocity(point + step, times)
                - ocean.velocity(point - step, times)
            )[d, 0] / (2.0 * space)
        rates = {
            "force": (
                ocean.density * ocean.velocity(point, around) @ (-1.0, 1.0),
                -2.0 * instant * gradient,
            ),
            "compression": (
                ocean.pressure(point, around) @ (-1.0, 1.0),
                -2.0 * instant * ocean.modulus * divergence,
            ),
        }
        for name, (found, wanted) in rates.items():
            worst[name] = max(worst[name], np.max(np.abs(found - wanted)))
            scale[name] = max(scale[name], np.max(np.abs(wanted)))
    for name, value in worst.items():
        check(f"the wave equation, {name}", value / scale[name], 1e-6)

    # nothing flows through the bottom and the walls
    flow, largest = 0.0, 0.0
    for r, a, b, direction in (
        (55.0, 0.2, 0.3, 0),
        (80.0, EXTENT, 0.3, 1),
        (80.0, -EXTENT, -0.1, 1),
        (80.0, 0.3, EXTENT, 2),
        (80.0, -0.2, -EXTENT, 2),
    ):
        _, gradient = ocean._mode(r, a, b)
        flow = max(flow, abs(gradient[direction]))
        largest = max(largest, *map(abs, gradient))
    check("the flow through the walls", flow / largest, 1e-12)

    # where the water is shallow and its compression does not matter, a wave
    # of the wave number k = sqrt(20) / R has the speed sqrt(g H)
    shallow = Ocean((0.0, 0.0, 0.0), 1.0e6, 1.0e2, 1000.0, 2.25e9, 10.0, 1.0)
    check(
        "the frequency in shallow water",
        abs(shallow.frequency / math.sqrt(20.0 * 10.0 * 1.0e2 / 1.0e12) - 1.0),
        1e-3,
    )
    return failures


def main(argv=None):
    """The command line; returns 1 if a check fails."""
    import argparse
    import sys

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("self-test", help="check the solution against its equations")
    args = parser.parse_args(argv)
    if args.command == "self-test":
        failures = self_test()
        if failures:
            print(f"{len(failures)} of the checks failed", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
