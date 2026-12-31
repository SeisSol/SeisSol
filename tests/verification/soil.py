# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Solutions for soils with hysteresis, on their own.

A soil with hysteresis (docs/off-fault-plasticity.rst) is a solid whose deviatoric
stress some elastic, perfectly plastic elements bear side by side (Iwan, 1967).
Under a shear strain that grows, they follow the backbone curve

    tau = G gamma / (1 + (gamma / gamma_r)^a),

and when the strain turns, the rules of Masing: the stress goes along the same
curve, magnified by two, from where it has turned.

This module has the elements (Backbone, Elements), and what becomes of waves that
run up from a rock into a layer of such a soil, along x:

  - simple_wave(): in closed form, as long as the load grows,
  - Column: by finite differences on a fine grid, for any waves, also with the
    ones that the free surface at the top of the layer reflects.

All tensors are arrays with the axes 3 x 3 at the end, and all strains those of
the tensor: a shear gamma has the entries gamma / 2.
"""

import math

import numpy as np

# beyond this strain, in units of the reference strain, all elements have yielded
LARGEST_STRAIN = 1000.0


class Unsupported(ValueError):
    """The case has no solution here."""


def norm(deviator):
    """sqrt(J_2) of deviators, the shear stress of a pure shear."""
    return np.sqrt(0.5 * np.einsum("...ij,...ij->...", deviator, deviator))


def deviator_of(stress):
    """The deviator of stresses, and their mean."""
    mean = np.einsum("...ii->...", stress) / 3.0
    return stress - mean[..., None, None] * np.eye(3), mean


class Backbone:
    """The elements of a backbone curve with the exponent `exponent`, `count` of
    them: their `shares` in the shear modulus, and their `strengths` in units of
    G gamma_r.

    Together, they are a line through points of the curve, or rather near it: at
    the strains x_1 < ... < x_N where they yield, above the curve by the share d of
    the stress, and between them below it by as much. A straight line from a
    point of a curve F to the next one lies below it by about h^2 / 8 of F, where
    h is the integral of sqrt(-F'' / F) from one to the other. That makes h^2 / 8 = 2 d
    for each of the N - 1 intervals; up to x_1, the elements follow the tangent, off
    from F by x_1^a = d; and x_N is LARGEST_STRAIN. The integral is computed by
    a quadrature here.
    """

    def __init__(self, count, exponent=1.0):
        self.exponent = float(exponent)
        strains = np.concatenate(([0.0], self._strains(int(count))))
        # the line through them, by its strains and stresses
        stresses = self.curve(strains) * (1.0 + self.deviation)
        stresses[1] = strains[1]
        self.strains, self.stresses = strains, stresses
        self.slopes = np.diff(stresses) / np.diff(strains)
        self.shares = self.slopes - np.append(self.slopes[1:], 0.0)
        self.strengths = self.shares * strains[1:]

    def curve(self, strain):
        """The curve itself, in units of gamma_r and G gamma_r."""
        return strain / (1.0 + strain**self.exponent)

    def _strains(self, count):
        a = self.exponent
        nodes, weights = np.polynomial.legendre.leggauss(12)
        # in u = x^(a / 2), the integrand is smooth, and in u = sinh(s) of the same size
        # everywhere
        last = math.asinh(LARGEST_STRAIN ** (0.5 * a))
        ends = np.linspace(0.0, last, 401)
        half = 0.5 * np.diff(ends)
        s = ends[:-1, None] + half[:, None] * (1.0 + nodes)
        u = np.sinh(s)
        integrand = (
            2.0
            / math.sqrt(a)
            * np.sqrt((1.0 + a) + (1.0 - a) * u**2)
            / (1.0 + u**2)
            * np.cosh(s)
        )
        pieces = half * (integrand @ weights)
        sums = np.concatenate(([0.0], np.cumsum(pieces)))

        def bending(strain):
            """h from zero up to the strain."""
            to = math.asinh(strain ** (0.5 * a))
            piece = min(int(np.searchsorted(ends, to, side="right")) - 1, 399)
            rest = 0.5 * (to - ends[piece])
            points = np.sinh(ends[piece] + rest * (1.0 + nodes))
            values = (
                2.0
                / math.sqrt(a)
                * np.sqrt((1.0 + a) + (1.0 - a) * points**2)
                / (1.0 + points**2)
                * np.sqrt(1.0 + points**2)
            )
            return float(sums[piece] + rest * (values @ weights))

        def root(function, low, high):
            for _ in range(200):
                middle = 0.5 * (low + high)
                if function(middle) < 0.0:
                    low = middle
                else:
                    high = middle
            return high

        whole = bending(LARGEST_STRAIN)
        self.deviation = root(
            lambda d: bending(d ** (1.0 / a))
            + (count - 1) * 4.0 * math.sqrt(d)
            - whole,
            0.0,
            1.0,
        )
        first = self.deviation ** (1.0 / a)
        strains = [first]
        for i in range(1, count - 1):
            wanted = bending(first) + i * 4.0 * math.sqrt(self.deviation)
            strains.append(
                math.exp(
                    root(
                        lambda x, wanted=wanted: bending(math.exp(x)) - wanted,
                        math.log(first),
                        math.log(LARGEST_STRAIN),
                    )
                )
            )
        return strains + [LARGEST_STRAIN]

    def stress(self, strain):
        """What the elements bear together under a strain that has only grown."""
        return np.interp(strain, self.strains, self.stresses)

    def strain(self, stress):
        """The strain under which they bear a stress; the largest one, if they
        cannot."""
        return np.interp(stress, self.stresses, self.strains)


class Elements:
    """The elements of a soil at a point, or at many: `borne` are their
    deviators, by element, by point and by the axes of the tensor."""

    def __init__(self, backbone, reference, deviator):
        """Elements with the reference stress G gamma_r `reference`, by point,
        under an initial load that has only grown up to the `deviator`."""
        deviator = np.asarray(deviator, dtype=float)
        points = deviator.shape[:-2]
        reference = np.broadcast_to(np.asarray(reference, dtype=float), points)
        along = (slice(None),) + (None,) * len(points)
        self.shares = backbone.shares[along]
        self.strengths = backbone.strengths[along] * reference
        size = norm(deviator)
        strain = backbone.strain(size / reference)
        stresses = np.minimum(self.shares * strain * reference, self.strengths)
        direction = deviator / np.where(size > 0.0, size, 1.0)[..., None, None]
        self.borne = stresses[..., None, None] * direction

    def load(self, deviator):
        """Turns the deviator into `deviator`: each element takes its share of what
        it changes by, and yields. Returns what they bear of it together."""
        gained = deviator - np.sum(self.borne, axis=0)
        loaded = self.borne + self.shares[..., None, None] * gained
        size = norm(loaded)
        yields = size > self.strengths
        kept = np.where(yields, self.strengths / np.where(yields, size, 1.0), 1.0)
        self.borne = kept[..., None, None] * loaded
        return np.sum(self.borne, axis=0)

    def scale(self, factor):
        """What the relaxation of the solid leaves of all of them."""
        self.borne = self.borne * np.asarray(factor)[..., None, None]


class Solid:
    """An isotropic elastic solid, with its speeds and impedances along x: for the
    waves of the velocities v_x, v_y and v_z."""

    def __init__(self, rho, mu, lam):
        self.rho, self.mu, self.lam = float(rho), float(mu), float(lam)
        self.bulk = self.lam + 2.0 * self.mu / 3.0
        p, s = math.sqrt((self.lam + 2.0 * self.mu) / self.rho), math.sqrt(
            self.mu / self.rho
        )
        self.speeds = np.array([p, s, s])
        self.impedances = self.rho * self.speeds


def simple_wave(soil, backbone, reference_strain, impedance, incoming, x, times):
    """The strain, the stress and the velocity at the depths `x` in a half space of
    soil and at the `times`, all positive, as rows by depth: a shear wave of
    the velocity `incoming`(t), which must not fall, runs up to its plane x = 0
    through a rock with the `impedance`.

    Where the load only grows, each strain travels with a speed of its own, c with
    rho c^2 = dtau / dgamma, from the plane on, and as the soil gets softer, the wave
    spreads. The velocity is the integral of c over the strain, and what the
    rock sends and gets back sets the strain at the plane: tau = Z (2 v_in - v)."""
    strains = backbone.strains * reference_strain
    stresses = backbone.stresses * soil.mu * reference_strain
    speeds = np.sqrt(backbone.slopes * soil.mu / soil.rho)
    velocities = np.concatenate(([0.0], np.cumsum(speeds * np.diff(strains))))
    loads = impedance * velocities + stresses

    def at_the_plane(t):
        return np.interp(2.0 * impedance * incoming(np.maximum(t, 0.0)), loads, strains)

    x, times = np.asarray(x, dtype=float), np.asarray(times, dtype=float)
    strain = np.zeros((x.size, times.size))
    for speed, most in zip(speeds, strains[1:]):
        arrived = at_the_plane(times[None, :] - x[:, None] / speed)
        strain = np.maximum(strain, np.minimum(arrived, most))
    return (
        strain,
        np.interp(strain, strains, stresses),
        np.interp(strain, strains, velocities),
    )


class Column:
    """A layer of soil from x = 0 up to its free surface at x = `height`, on a
    half space of rock, under waves that come up through the rock.

    `soil` and `rock` are Solids, `initial` is the initial stress in the soil
    and `reference_strain` its gamma_r (infinity for none).
    """

    def __init__(self, soil, rock, height, backbone, reference_strain, initial=None):
        self.soil, self.rock, self.height = soil, rock, float(height)
        self.backbone, self.reference_strain = backbone, float(reference_strain)
        self.initial = np.zeros((3, 3)) if initial is None else np.array(initial)

    def solve(self, incoming, end, cells, positions, open_end=False):
        """Up to the time `end`, on `cells` cells, under the velocities
        `incoming`(t) of the waves in the rock at x = 0, an array with v_x, v_y and
        v_z along its last axis: a dictionary with the `time` of the steps, the
        `velocity` and the `stress` (without the initial one) at the `positions` in
        the soil, by step and position, the velocity at the `base` x = 0, and the
        integral `eta` of the accumulated plastic strain over the layer.

        The velocity lives on the grid and at the steps, and the stress halfway
        between both (the leapfrog scheme, of second order). The rock is exact: a
        plane that moves with v sends back v - v_in, and thus holds against the soil
        with the traction Z (v - 2 v_in). With `open_end`, the free surface is
        one that a wave leaves by, for elastic waves."""
        soil, rock = self.soil, self.rock
        dx = self.height / cells
        steps = int(math.ceil(end / (0.95 * dx / soil.speeds[0])))
        dt = end / steps
        elements = None
        base, _ = deviator_of(self.initial)
        if math.isfinite(self.reference_strain):
            elements = Elements(
                self.backbone,
                np.full(cells, soil.mu * self.reference_strain),
                np.broadcast_to(base, (cells, 3, 3)),
            )

        velocity = np.zeros((cells + 1, 3))
        stress = np.zeros((cells, 3, 3))
        eta = np.zeros(cells)
        positions = np.asarray(positions, dtype=float)
        grid = np.linspace(0.0, self.height, cells + 1)
        middles = grid[:-1] + 0.5 * dx
        # the points of the grid on both sides of the positions, and their weights
        node = np.clip(np.searchsorted(grid, positions) - 1, 0, cells - 1)
        node_weight = ((positions - grid[node]) / dx)[:, None]
        middle = np.clip(np.searchsorted(middles, positions) - 1, 0, cells - 2)
        middle_weight = ((positions - middles[middle]) / dx)[:, None, None]

        def between(values, first, weight):
            return (1.0 - weight) * values[first] + weight * values[first + 1]

        times = np.arange(steps + 1) * dt
        velocities = np.zeros((steps + 1, positions.size, 3))
        # the stress halfway before and after each step
        halfway = np.zeros((steps + 2, positions.size, 3, 3))
        at_base = np.zeros((steps + 1, 3))
        etas = np.zeros(steps + 2)
        identity = np.eye(3)
        at_rock = rock.impedances * dt / (soil.rho * dx)
        at_end = soil.impedances * dt / (soil.rho * dx) if open_end else np.zeros(3)
        waves = incoming((np.arange(steps) + 0.5) * dt)

        for n in range(steps + 1):
            # the stress from t - dt / 2 to t + dt / 2; the first time, over half a step
            # from the start, where all rests
            gradient = (velocity[1:] - velocity[:-1]) / dx * dt
            strain = np.zeros((cells, 3, 3))
            strain[:, 0, :] += 0.5 * gradient
            strain[:, :, 0] += 0.5 * gradient
            stress = stress + 2.0 * soil.mu * strain
            stress += soil.lam * gradient[:, 0, None, None] * identity
            if elements is not None:
                deviator, _ = deviator_of(stress)
                released = deviator + base - elements.load(deviator + base)
                stress -= released
                eta += norm(released) / (2.0 * soil.mu)
            halfway[n + 1] = between(stress, middle, middle_weight)
            etas[n + 1] = np.sum(eta) * dx
            if n == steps:
                break
            traction = stress[:, 0, :]
            velocity[1:-1] += dt / (soil.rho * dx) * (traction[1:] - traction[:-1])
            pull = 2.0 * dt / (soil.rho * dx) * traction
            velocity[0] = (
                (1.0 - at_rock) * velocity[0] + pull[0] + 4.0 * at_rock * waves[n]
            ) / (1.0 + at_rock)
            velocity[-1] = ((1.0 - at_end) * velocity[-1] - pull[-1]) / (1.0 + at_end)
            velocities[n + 1] = between(velocity, node, node_weight)
            at_base[n + 1] = velocity[0]
        return {
            "time": times,
            "velocity": velocities,
            "stress": 0.5 * (halfway[:-1] + halfway[1:]),
            "base": at_base,
            "eta": 0.5 * (etas[:-1] + etas[1:]),
        }

    def in_the_rock(self, solution, incoming, x, times):
        """The velocity and the stress in the rock at x < 0: the waves that come up,
        and those that the layer sends back."""
        rock = self.rock
        velocity = np.zeros((len(times), 3))
        stress = np.zeros((len(times), 3, 3))
        for axis, (speed, impedance) in enumerate(zip(rock.speeds, rock.impedances)):
            rising = incoming(times - x / speed)[:, axis]
            left = times + x / speed
            back = np.interp(left, solution["time"], solution["base"][:, axis])
            back = np.where(left > 0.0, back - incoming(left)[:, axis], 0.0)
            velocity[:, axis] = rising + back
            traction = impedance * (back - rising)
            stress[:, 0, axis] = stress[:, axis, 0] = traction
            if axis == 0:
                lateral = rock.lam / (rock.lam + 2.0 * rock.mu) * traction
                stress[:, 1, 1] = stress[:, 2, 2] = lateral
        return velocity, stress


def self_test():
    """Hold the elements and the column against what is known in closed form.

    Returns the failures, as text.
    """
    failures = []

    def check(label, deviation, tolerance):
        status = "ok" if deviation <= tolerance else "FAILED"
        print(
            f"[{status}] {label}: deviation {deviation:.3g}, tolerance {tolerance:.3g}"
        )
        if not deviation <= tolerance:
            failures.append(label)

    # the elements against the curve they are chosen for: what the manual says
    strains = np.geomspace(1e-6, LARGEST_STRAIN, 200001)
    for exponent, count, promised in (
        (1.0, 10, 0.013),
        (1.0, 20, 0.0032),
        (0.919, 10, 0.0185),
        (0.919, 20, 0.0045),
    ):
        backbone = Backbone(count, exponent)
        off = np.abs(backbone.stress(strains) / backbone.curve(strains) - 1.0)
        check(
            f"{count} elements along the curve with the exponent {exponent}",
            float(np.max(off)),
            promised,
        )
    check(
        "the shares of the elements", abs(float(np.sum(backbone.shares)) - 1.0), 1e-13
    )

    # a pure shear that turns twice, along the rules of Masing
    backbone = Backbone(10)
    direction = np.zeros((3, 3))
    direction[0, 1] = direction[1, 0] = 1.0
    path = np.concatenate(
        (
            np.linspace(0.0, 5.0, 101),
            np.linspace(5.0, -3.0, 161)[1:],
            np.linspace(-3.0, 8.0, 221)[1:],
        )
    )
    elements = Elements(backbone, 1.0, np.zeros((3, 3)))
    borne, elastic = [0.0], np.zeros((3, 3))
    for change in np.diff(path):
        # the deviator is what the elements bear, plus the elastic change of it
        elastic = np.sum(elements.borne, axis=0) + change * direction
        borne.append(elements.load(elastic)[0, 1])

    def masing(strain):
        """Up to 5, down to -3, and up again, past 5 where the loop closes."""
        up = backbone.stress(np.abs(path[:101]))
        top, bottom = 5.0, -3.0
        at_top = backbone.stress(top)
        down = at_top - 2.0 * backbone.stress(0.5 * (top - strain[101:261]))
        at_bottom = down[-1]
        again = strain[261:]
        back = np.where(
            again <= top,
            at_bottom + 2.0 * backbone.stress(0.5 * (again - bottom)),
            backbone.stress(np.abs(again)),
        )
        return np.concatenate((up, down, back))

    check(
        "the loops of a shear that turns",
        float(np.max(np.abs(np.array(borne) - masing(path)))),
        1e-12,
    )
    # an initial load gives the elements what the same strain would
    started = Elements(backbone, 2.0, 2.0 * backbone.stress(1.7) * direction)
    strained = Elements(backbone, 2.0, np.zeros((3, 3)))
    strained.load(2.0 * 1.7 * direction)
    check(
        "the elements under an initial load",
        float(np.max(np.abs(started.borne - strained.borne))),
        1e-12,
    )

    # elastic waves in the column: the layer sends back and lets through what the
    # impedances say, and doubles the velocity at its surface
    rock = Solid(2600.0, 1.04e10, 2.08e10)
    soil = Solid(2000.0, 1.28e9, 2.56e9)

    def pulse(t, length):
        s = 2.0 * np.clip(np.asarray(t) / length, 0.0, 1.0) - 1.0
        return (1.0 - s * s) ** 3

    def incoming(t):
        return np.stack(
            (0.2 * pulse(t, 0.05), 0.3 * pulse(t, 0.09), -0.1 * pulse(t, 0.07)), axis=-1
        )

    column = Column(soil, rock, 96.0, backbone, math.inf)
    solution = column.solve(incoming, 0.2, 384, [30.0])
    exact = np.zeros((solution["time"].size, 3))
    for axis in range(3):
        z_rock, z_soil = rock.impedances[axis], soil.impedances[axis]
        through = 2.0 * z_rock / (z_rock + z_soil)
        echo = (z_soil - z_rock) / (z_soil + z_rock)
        for n in range(6):
            # up through the layer for the n-th time, and down from its surface
            for way in (2 * n * 96.0 + 30.0, 2 * (n + 1) * 96.0 - 30.0):
                late = solution["time"] - way / soil.speeds[axis]
                exact[:, axis] += through * echo**n * incoming(late)[:, axis]
    check(
        "elastic waves in the layer",
        float(
            np.max(np.abs(solution["velocity"][:, 0] - exact)) / np.max(np.abs(exact))
        ),
        1e-3,
    )

    # a shear load that grows in a half space of soil up to twice the reference strain:
    # each strain at its speed, in any direction across the column. (The curve of the
    # elements has corners, and so has the wave: hence the slow approach.)
    def ramp(t):
        s = np.clip(np.asarray(t) / 0.06, 0.0, 1.0)
        return 0.15 * s**2 * (3.0 - 2.0 * s)

    along = np.array([0.0, 0.6, -0.8])
    strain = 3e-4
    errors = []
    for cells in (200, 400, 800):
        column = Column(soil, rock, 200.0, backbone, strain)
        # (the wave has not come to the end of the layer yet)
        solution = column.solve(
            lambda t: ramp(t)[..., None] * along, 0.2, cells, [10.0, 40.0, 70.0]
        )
        _, stress, velocity = simple_wave(
            soil,
            backbone,
            strain,
            rock.impedances[1],
            ramp,
            [10.0, 40.0, 70.0],
            solution["time"],
        )
        off_velocity = solution["velocity"] - velocity.T[..., None] * along
        off_stress = solution["stress"][:, :, 0, :] + stress.T[..., None] * along
        errors.append(
            max(
                float(np.max(np.abs(off_velocity)) / np.max(velocity)),
                float(np.max(np.abs(off_stress)) / np.max(stress)),
            )
        )
    check("a load that grows in a half space of soil", errors[-1], 1.2e-2)
    check("its error on cells half as large", errors[-1] / errors[-2], 0.8)

    # and the column under waves that turn, in all three components at once: the
    # solutions on finer and finer grids approach each other
    initial = np.array([[-1e6, 1e5, 0.0], [1e5, -1e6, 0.0], [0.0, 0.0, -1e6]])
    column = Column(soil, rock, 96.0, backbone, strain, initial)
    times = np.linspace(0.0, 0.3, 601)
    found = []
    for cells in (192, 384, 768):
        solution = column.solve(incoming, 0.3, cells, [5.0, 50.0, 90.0])
        parts = [
            solution[name].reshape(solution["time"].size, -1)
            for name in ("velocity", "stress")
        ]
        found.append(
            [
                np.stack(
                    [np.interp(times, solution["time"], entry) for entry in part.T]
                )
                for part in parts
            ]
        )
    coarse, fine = (
        max(
            float(np.max(np.abs(a - b)) / np.max(np.abs(b)))
            for a, b in zip(found[i], found[i + 1])
        )
        for i in (0, 1)
    )
    check("waves that turn in the layer, on finer grids", fine, 1e-2)
    check("and their change from grid to grid", fine / coarse, 0.8)
    return failures


def main(argv=None):
    """The command line; returns 1 if a check fails."""
    import argparse
    import sys

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("self-test", help="check the solutions against closed forms")
    args = parser.parse_args(argv)
    if args.command == "self-test":
        failures = self_test()
        if failures:
            print(f"{len(failures)} of the checks failed", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
