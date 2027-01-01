# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""A closed fault, along a ring, that slips along itself.

This is the exact solution of the cases on ring432-fault-upright: the face
between the two layers of a ring (see ring.py) is a fault, on which everything
is the same all around the ring and along its axis. So is the slip then, whether
it goes around the ring, along the axis or both, and the two layers slide past
each other without a gap: the fault keeps its normal stress for good, however
far it slips. On a mesh of plane faces, the slip would open and close it.

With the radius r, the velocity v around the ring and the shear stress t on the
cylinders around the axis solve

    rho dv/dt = dt/dr + 2 t / r,    dt/dt = mu (dv/dr - v / r),

and those along the axis

    rho dv/dt = dt/dr + t / r,      dt/dt = mu dv/dr,

in both of the layers, with t = 0 at the free surfaces of the ring, and at the
fault, a stress that is the same on both sides and a velocity that jumps by the
slip rate. Next to the fault, that is a pair of plane waves, so that the slip
rate V takes eta V off the traction as on a plane fault, with the radiation
damping eta of the two media, and what is left depends on the waves that arrive
at the fault: those that the curvature scatters, and those that come back from
the surfaces. fault1d.Problem has a place for that already, where the media of a
plane fault relax. Here, the state of both layers takes it, at Chebyshev points
along the radius, and all of its friction laws hold as they are.

In the terms of fault1d.Problem, x is the distance from the fault, away from the
axis, y goes around the ring, and z along its axis.
"""

import math

import fault1d
import numpy as np
import ring

# the points along the radius of a layer, for errors far below those of the scheme:
# less than 4e-4 of the slip rate where it sets in all at once, 1e-5 of the slip
POINTS = 32
# the length of the ring along its axis: that of ring432 in minimesh.py
LENGTH = 90.0


class Waves:
    """The waves in the two layers of a ring that slide past each other, in place of
    a fault1d.Relaxation: the variables that a time integration carries along are
    the velocity and the shear stress at the points of the inner layer, and those of
    the outer one, for the motion around the ring and for the one along its axis.
    An anelastic layer has a variable more at each point for each of its mechanisms
    (see fault1d.Anelasticity), the rate at which this one takes stress away.

    The ends of the layers take their conditions weakly: the wave that enters a layer
    there is drawn to the one that the condition asks for, at the rate at which a
    discontinuous Galerkin method of the same degree would do it."""

    def __init__(self, inner, outer, radii=ring.RADII, count=POINTS):
        self.media = (inner, outer)
        self.layers, self._mechanisms = [], []
        for side, medium in enumerate(self.media):
            dispersion = medium.dispersion
            if not medium.is_isotropic() or medium.porosity is not None:
                raise fault1d.Unsupported("the ring takes isotropic solids")
            if dispersion is None:
                self._mechanisms.append(())
            elif isinstance(dispersion, fault1d.Anelasticity):
                self._mechanisms.append(
                    tuple(zip(dispersion.frequencies, dispersion.s_coefficients))
                )
            else:
                raise fault1d.Unsupported("the ring takes solids that do not yield")
            shear = medium.stiffness[3, 3]
            material = {
                "rho": medium.rho,
                "mu": shear,
                "lambda": medium.stiffness[0, 0] - 2.0 * shear,
            }
            self.layers.append(
                ring.Layer(radii[side], radii[side + 1], material, count)
            )
        self.radius = radii[1]
        self._count = count
        # the first variable of either layer, and the number of all
        sizes = [(2 + len(mechanisms)) * count for mechanisms in self._mechanisms]
        self._starts, self._size = (0, sizes[0]), sum(sizes)
        impedances = [medium.impedance[1, 1] for medium in self.media]
        self.eta = 1.0 / sum(1.0 / impedance for impedance in impedances)

        # the points at the fault: the outer end of the inner layer, and the inner end
        # of the outer one
        ends = (0, count - 1)
        velocities = [self._place(side, 0, end) for side, end in enumerate(ends)]
        stresses = [self._place(side, 1, end) for side, end in enumerate(ends)]
        # what the waves that arrive at the fault take off the traction of a welded one
        self._history = self.eta * (
            velocities[0]
            - stresses[0] / impedances[0]
            - velocities[1]
            - stresses[1] / impedances[1]
        )
        self._operators, self._sources = zip(
            *(self._equations(around, impedances) for around in (True, False))
        )
        # the largest rate of the equations, which a time step has to resolve
        self.fastest = max(
            float(np.abs(np.linalg.eigvals(operator)).max())
            for operator in self._operators
        )

    def _field(self, side, field):
        """The places of a field of a layer among the variables: its velocity (0), its
        shear stress (1), and what its mechanisms hold (from 2 on)."""
        start = self._starts[side] + field * self._count
        return slice(start, start + self._count)

    def _place(self, side, field, point):
        """The row that takes a field at a point of a layer out of the variables."""
        row = np.zeros(self._size)
        row[self._field(side, field).start + point] = 1.0
        return row

    def _equations(self, around, impedances):
        """The matrix of the equations of one of the motions, the one around the ring or
        the one along its axis, and the vector that the slip rate enters them with."""
        n = self._count
        operator = np.zeros((self._size, self._size))
        source = np.zeros(self._size)
        for side, (layer, impedance) in enumerate(zip(self.layers, impedances)):
            over = np.diag(1.0 / layer.r)
            velocity, stress = self._field(side, 0), self._field(side, 1)
            # the forces, and the rate at which the strain loads the unrelaxed medium
            forces = np.zeros((n, self._size))
            forces[:, stress] = layer.slope + (2.0 if around else 1.0) * over
            loading = np.zeros((n, self._size))
            loading[:, velocity] = layer.slope - (1.0 if around else 0.0) * over
            loading *= layer.shear
            forced, loaded = np.zeros(n), np.zeros(n)
            speed = impedance / layer.density
            rate = speed * n * (n - 1) / (layer.outer - layer.inner)
            for end, sign in ((0, 1.0), (n - 1, -1.0)):
                # the stress there, less the one that the condition asks for: none at
                # the surfaces, and at the fault the one that the arriving waves and
                # the slip rate leave
                excess, slipping = self._place(side, 1, end), 0.0
                if (end == 0) == (side == 0):
                    excess = excess + self._history
                    slipping = self.eta
                for rows, values, scale in (
                    (forces, forced, sign * rate * layer.density / impedance),
                    (loading, loaded, rate),
                ):
                    rows[end] -= scale * excess
                    values[end] -= scale * slipping
            operator[velocity], source[velocity] = (
                forces / layer.density,
                forced / layer.density,
            )
            operator[stress], source[stress] = loading, loaded
            for index, (frequency, share) in enumerate(self._mechanisms[side], 2):
                held = self._field(side, index)
                operator[stress, held] -= np.eye(n)
                operator[held] = frequency * share * loading
                operator[held, held] -= frequency * np.eye(n)
                source[held] = frequency * share * loaded
        return operator, source

    # what fault1d.Problem carries along ---------------------------------

    def start(self):
        """The variables of a ring at rest, for either motion."""
        return np.zeros((self._size, 2))

    def history(self, memory):
        """What the waves take off the traction around the ring and along its axis, but
        for the radiation damping."""
        return self._history @ memory

    def change(self, memory, rate):
        """The time derivative of the variables for the slip rate `rate` around the ring
        and along its axis."""
        return np.column_stack(
            [
                operator @ memory[:, motion] + source * rate[motion]
                for motion, (operator, source) in enumerate(
                    zip(self._operators, self._sources)
                )
            ]
        )

    # what they were ----------------------------------------------------

    def record(self, rates, step):
        """The variables at all times (times, variables, motions), for the slip rates
        `rates` (times, motions) at intervals of `step`, by the scheme of Runge and
        Kutta that fault1d.Problem takes. The slip rate in the middle of a step follows
        from the cubic polynomial through the ones around it."""
        rates = np.asarray(rates, dtype=float)
        # the fault is at rest before
        padded = np.vstack((np.zeros((1, 2)), rates, 2.0 * rates[-1:] - rates[-2:-1]))
        middle = (9.0 * (padded[1:-2] + padded[2:-1]) - padded[:-3] - padded[3:]) / 16.0
        states = np.zeros((len(rates), self._size, 2))
        memory = self.start()
        for index, half in enumerate(middle):
            k1 = self.change(memory, rates[index])
            k2 = self.change(memory + 0.5 * step * k1, half)
            k3 = self.change(memory + 0.5 * step * k2, half)
            k4 = self.change(memory + step * k3, rates[index + 1])
            memory = memory + step / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            states[index + 1] = memory
        return states

    def resistance(self, states, rates):
        """What the waves take off the traction of the fault at all times, around the
        ring and along its axis, from the variables and the slip rates."""
        return np.einsum("p,tpm->tm", self._history, states) + self.eta * rates

    def fields(self, states, side, r):
        """The velocities and the shear stresses around the ring and along its axis at
        the radius r of a layer, each (times, motions), from the variables."""
        layer = self.layers[side]
        weights = np.array([layer.at(unit, r)[0] for unit in np.eye(self._count)])
        return tuple(
            np.einsum("p,tpm->tm", weights, states[:, self._field(side, field)])
            for field in (0, 1)
        )


class SlidingRing(fault1d.Problem):
    """The slip of a fault along the face between the layers of a ring, whose friction
    and loading are those of a fault1d.Problem with the medium of the inner layer at
    x < 0 and the one of the outer layer at x > 0.

    The reference point of the case lies on the axis, on the inner side of the whole
    fault. The normal of the fault points outwards then, and where the axis is the
    vertical one, so that all normals are horizontal, the strike is the same direction
    around the ring everywhere, and the dip the one down along the axis: the frame of
    a plane fault with a reference point at x < 0."""

    def __init__(
        self, dynamic_rupture, fault, inner, outer, radii=ring.RADII, count=POINTS
    ):
        rupture = {key.lower(): value for key, value in dynamic_rupture.items()}
        if int(rupture.get("refpointmethod", 0)) != 0:
            raise fault1d.Unsupported("the ring takes a reference point on its axis")
        if any(float(rupture.get(name, 0.0)) != 0.0 for name in ("xref", "yref")):
            raise fault1d.Unsupported("the reference point is not on the axis")
        super().__init__(rupture | {"xref": "-1.0"}, fault, inner, outer)
        self.relaxation = Waves(inner, outer, radii, count)
        self.recorded = None

    def solve(self, end, step):
        """Integrates up to `end` with steps of `step`, and records the waves; returns
        the series."""
        series = super().solve(end, step)
        rates = np.column_stack((series["slip-rate-y"], series["slip-rate-z"]))
        self.recorded = self.relaxation.record(rates, step)
        return series

    def radiated(self, series, x):
        """The velocity and the stress of the waves at the distance x from the fault, as
        fault1d.Problem.radiated() gives them. They are those of the last solution."""
        side = 0 if x < 0.0 else 1
        velocities, stresses = self.relaxation.fields(
            self.recorded, side, self.relaxation.radius + x
        )
        velocity = np.zeros((len(velocities), 3))
        velocity[:, 1:] = velocities
        stress = np.zeros((len(velocities), 6))
        for motion, name in enumerate(("xy", "xz")):
            stress[:, fault1d.VOIGT.index(name)] = stresses[:, motion]
        return velocity, stress

    def energies(self, series, length=LENGTH):
        """The energies of the energy output (docs/energy-output.rst) over the time, of a
        ring with this length along its axis: those of the fault, as
        run_case.compare_fault1d_energies has them, and those of the waves, of an anelastic
        ring without the energy of its strain; and next to them, the integral of the size
        of the momentum of its parts."""
        time = series["time"]
        area = 2.0 * math.pi * self.relaxation.radius * length
        rate = np.column_stack((series["slip-rate-y"], series["slip-rate-z"]))

        def integral(values):
            return np.concatenate(
                ([0.0], np.cumsum(0.5 * (values[1:] + values[:-1]) * np.diff(time)))
            )

        slip = np.column_stack([integral(column) for column in rate.T])
        resisted = self.relaxation.resistance(self.recorded, rate)
        inner, outer = (medium.stiffness[3, 3] for medium in self.relaxation.media)
        potency = area * series["accumulated-slip"]
        # the kinetic energy and that of the strain, of either layer
        waves, moving = np.zeros((2, 2, time.size)), np.zeros(time.size)
        nodes, weights = np.polynomial.legendre.leggauss(
            self.relaxation.layers[0].r.size + 1
        )
        for side, layer in enumerate(self.relaxation.layers):
            half = 0.5 * (layer.outer - layer.inner)
            for node, weight in zip(nodes, weights):
                r = 0.5 * (layer.inner + layer.outer) + half * node
                velocities, stresses = self.relaxation.fields(self.recorded, side, r)
                around = 2.0 * math.pi * r * length * half * weight
                squares = np.sum(velocities**2, axis=1)
                sheared = np.sum(stresses**2, axis=1)
                waves[side, 0] += 0.5 * around * layer.density * squares
                waves[side, 1] += 0.5 * around / layer.shear * sheared
                moving += around * layer.density * np.sqrt(squares)
        found = {
            "potency": potency,
            "seismic_moment": 2.0 * inner * outer / (inner + outer) * potency,
            "total_frictional_work": area * integral(np.sum(rate * resisted, axis=1)),
            "static_frictional_work": 0.5 * area * np.sum(resisted * slip, axis=1),
        }
        media = self.relaxation.media
        known = 2 if all(medium.dispersion is None for medium in media) else 1
        for medium, energies in zip(media, waves):
            for name, energy in zip(medium.energy_names[:known], energies):
                found[name] = found.get(name, 0.0) + energy
        return found, moving


# --------------------------------------------------------------------------
# self-test
# --------------------------------------------------------------------------


def _bessel(order, z):
    """The modified Bessel functions exp(-z) I(z) and exp(z) K(z) of a whole order, for
    z in the right half-plane, by the trapezoidal rule on their integrals."""
    z = np.asarray(z, dtype=complex)
    count = 64 + 4 * int(np.abs(z).max())
    angles = 2.0 * np.pi * np.arange(count) / count
    first = np.zeros(z.shape, dtype=complex)
    for angle in angles:
        first += np.exp(z * (math.cos(angle) - 1.0)) * math.cos(order * angle)
    # exp(-z (cosh t - 1)) falls below the rounding at `reach`
    reach = math.acosh(1.0 + 45.0 / z.real.min())
    points = np.linspace(-reach, reach, 64 + 8 * int(reach * np.abs(z).max()))
    second = np.zeros(z.shape, dtype=complex)
    for t in points:
        second += np.exp(-z * (math.cosh(t) - 1.0)) * math.cosh(order * t)
    return first / count, 0.5 * (points[1] - points[0]) * second


def _transfer(media, radii, order, s, r):
    """The Laplace transforms of the velocity and of the stress at the radius r per
    slip rate, for the motion around the ring (order=1) or along its axis (0)."""
    middle = radii[1]
    sides = []
    for side, medium in enumerate(media):
        # the root of what the shear modulus relaxes to, over the unrelaxed one
        root = np.ones(s.shape, dtype=complex)
        if medium.dispersion is not None:
            root = np.sqrt(1.0 + medium.dispersion.impedance_excess(s))
        k = s / medium.shear_speed / root
        impedance = medium.impedance[1, 1] * root
        free = radii[2 * side]
        sign = 1.0 if side == 0 else -1.0
        first, second = _bessel(order + 1, k * free)
        # the wave that comes back from the free surface, per one that goes to it
        back = first / second if side == 0 else second / first

        def at(r, k=k, impedance=impedance, free=free, sign=sign, back=back):
            towards = np.exp(sign * k * (r - middle))
            away = np.exp(sign * k * (2.0 * free - r - middle)) * back
            velocity, stress = 0.0, 0.0
            for wave, kind in ((towards, 0), (away, 1)):
                # I grows with the radius, and K falls
                index = kind if sign > 0.0 else 1 - kind
                velocity = velocity + wave * _bessel(order, k * r)[index]
                share = wave * _bessel(order + 1, k * r)[index]
                stress = stress + impedance * (share if index == 0 else -share)
            return velocity, stress

        sides.append(at)
    (inner, left), (outer, right) = sides[0](middle), sides[1](middle)
    # per stress at the fault
    traction = 1.0 / (outer / right - inner / left)
    velocity, stress = sides[int(r > middle)](r)
    scale = traction / (left if r <= middle else right)
    return velocity * scale, stress * scale


def self_test():
    """Checks the solution against the one by Bessel functions, against that of a plane
    fault and against the balance of its energies; returns the failed checks."""
    failures = []

    def check(name, value, limit):
        ok = value <= limit
        print(f"[{'ok' if ok else 'FAILED'}] {name}: {value:.3g} (<= {limit:.3g})")
        if not ok:
            failures.append(name)

    hard = fault1d.Medium.isotropic(2700.0, 3.24e10, 3.24e10)
    soft = fault1d.Medium.isotropic(2300.0, 9.0e9, 1.2e10)

    def deviation(found, exact):
        return float(np.abs(found - exact).max() / np.abs(exact).max())

    # a pulse of slip, in either motion on its own, with waves that cross the ring a few
    # times: the transform of a Gauss pulse, by the sum over the frequencies of a period
    # that the solution has decayed in, along a line in the right half-plane
    width, center, end = 3.0e-3, 1.95e-2, 4.0e-2
    period, damping = 4.0 * end, 8.0 / end
    frequencies = 2.0 * np.pi / period * np.arange(int(2.0 / width * period))
    s = damping + 1j * frequencies
    transform = width * math.sqrt(math.pi) * np.exp((0.5 * s * width) ** 2 - s * center)
    weights = np.where(frequencies > 0.0, 2.0, 1.0) / period * transform
    lossy = [
        fault1d.Medium.isotropic(*values, fault1d.Anelasticity(40, q, 60.0, 100.0, 3))
        for values, q in (
            ((2700.0, 3.24e10, 3.24e10), 20),
            ((2300.0, 9.0e9, 1.2e10), 10),
        )
    ]
    for kind, media in (("elastic", (hard, soft)), ("anelastic", lossy)):
        waves = Waves(*media, count=28)
        step = end / math.ceil(end * waves.fastest)
        time = step * np.arange(round(end / step) + 1)
        pulse = np.exp(-(((time - center) / width) ** 2))
        states = waves.record(np.column_stack((pulse, pulse)), step)
        shown = np.arange(0, time.size, 16)
        turns = np.exp(np.multiply.outer(time[shown], s)) * weights
        for motion, order, name in (
            (0, 1, "around the ring"),
            (1, 0, "along the axis"),
        ):
            worst = 0.0
            for r in (41.0, 60.0, 73.0):
                found = waves.fields(states, int(r > 60.0), r)
                for one, other in zip(found, _transfer(media, ring.RADII, order, s, r)):
                    worst = max(
                        worst, deviation(one[shown, motion], (turns @ other).real)
                    )
            check(f"{kind} layers, {name}: against Bessel functions", worst, 2e-6)

    # a fault that weakens, whose slip turns away from the strike
    rupture = {"FL": "16", "t_0": "4.0e-3"}
    fault = {
        "T_n": -60.0e6, "T_s": 30.0e6, "T_d": -15.0e6,
        "Tnuc_s": 0.0, "Tnuc_d": -12.0e6,
        "mu_s": 0.6, "mu_d": 0.4, "d_c": 0.02, "cohesion": 0.0,
    }  # fmt: skip
    problem = SlidingRing(rupture, fault, hard, soft)
    end = 1.6e-2
    series = problem.solve(end, end / math.ceil(end * problem.relaxation.fastest))
    check("a fault that weakens: its slip, over 0.05 m", 0.05 / series["slip"][-1], 1.0)
    energies, _ = problem.energies(series)
    stored = energies["elastic_kinetic_energy"] + energies["elastic_strain_energy"]
    error = deviation(stored, energies["total_frictional_work"])
    check("a fault that weakens: the energy of the waves", error, 5e-5)
    load = np.array([problem.loading(t)[1:] for t in series["time"]])
    rates = np.column_stack((series["slip-rate-y"], series["slip-rate-z"]))
    left = load - problem.relaxation.resistance(problem.recorded, rates)
    error = deviation(np.hypot(*left.T), series["traction"])
    check("a fault that weakens: the traction that the waves leave", error, 1e-4)

    # a ring so wide that its layers are plane, until a wave comes back from a surface:
    # with a friction law, and with a smooth slip rate, whose waves the points resolve,
    # more of them here, since the slip is shorter than those of the cases
    wide = tuple(1.0e6 + r for r in ring.RADII)
    thickness = ring.RADII[1] - ring.RADII[0]
    end = 2.0 * thickness / hard.shear_speed
    aging = {
        "FL": "3", "t_0": "8.0e-3", "RS_f0": "0.6", "RS_sr0": "1e-6", "RS_b": "0.012",
        "RS_iniSlipRate1": "1e-16", "RS_iniSlipRate2": "0.0",
    }  # fmt: skip
    stressed = {
        "T_n": -120.0e6, "T_s": -70.0e6, "T_d": -30.0e6,
        "Tnuc_s": -55.0e6, "Tnuc_d": 0.0, "rs_a": 0.008, "rs_sl0": 0.01,
    }  # fmt: skip
    given = {
        "strike_slip": 1.0, "dip_slip": 0.5,
        "rupture_onset": 0.0, "rupture_rise_time": 1.6e-2,
    }  # fmt: skip
    for name, rupture, fault, distances in (
        ("ages", aging, stressed, ()),
        ("is told how to slip", {"FL": "34"}, given, (-15.0, -4.0, 4.0, 15.0)),
    ):
        problem = SlidingRing(rupture, fault, hard, soft, wide, 48)
        plane = fault1d.Problem(rupture | {"XRef": "-1.0"}, fault, hard, soft)
        step = end / math.ceil(end * problem.relaxation.fastest)
        bent, straight = (one.solve(end, step) for one in (problem, plane))
        worst = max(
            deviation(bent[quantity], straight[quantity])
            for quantity in ("slip-rate-y", "slip-rate-z", "traction", "slip")
        )
        check(f"a wide ring that {name}: the fault", worst, 1e-3)
        for x in distances:
            medium = hard if x < 0.0 else soft
            before = bent["time"] < (2.0 * thickness - abs(x)) / medium.shear_speed
            worst = max(
                deviation(one[before], other[before])
                for one, other in zip(
                    problem.radiated(bent, x), plane.radiated(straight, x)
                )
            )
            check(f"a wide ring that {name}: the waves at {x:g} m", worst, 1e-3)
    return failures


def main(argv=None):
    """The command line; returns 1 if a check fails."""
    import argparse
    import sys

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("self-test", help="check the solution against other ones")
    args = parser.parse_args(argv)
    if args.command == "self-test":
        failures = self_test()
        if failures:
            print(f"{len(failures)} of the checks failed", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
