# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""A layer that softens with the square of the distance from its middle, and swings.

This is the exact solution of the case graded-layer. The layer |z| <= H lies
between two free surfaces, and has no end along x and y. Its density is the same
everywhere, and all of its moduli follow

    m(z) = 1 - (z / L)^2,    L > H.

A wave along z whose particles move along x, or along z, obeys

    rho dv/dt = ds/dz,    ds/dt = M m dv/dz,

with the velocity v, the stress s, and the modulus M in the middle of the layer.
The Legendre polynomial p(z) = P_n(z / L) solves

    d/dz (m dp/dz) = -k^2 p,    k^2 = n (n + 1) / L^2,

so that the velocity and the stress keep their shapes along z,

    v = u(t) p,    s = M e(t) m dp/dz,    de/dt = u,    rho du/dt = -k^2 M e,

and the layer swings at the frequency k sqrt(M / rho). No stress acts on its
surfaces where dp/dz vanishes there: H / L is the largest zero of the derivative
of P_n.

The shapes stay with attenuation as well, if the quality factors are the same
everywhere. The stress then takes the strains h_l that the mechanisms follow with
(see fault1d.Anelasticity),

    s = M_U (e - sum_l Y_l h_l) m dp/dz,    dh_l/dt = omega_l (e - h_l).

And they stay in a porous solid of one permeability (see fault1d.Porosity), whose
fluid moves relative to the skeleton by the shape of v, under a pressure of the
shape of s. All of them leave a few linear differential equations with constant
coefficients in time.
"""

import numpy as np
from numpy.polynomial import Legendre


def surface_of(order):
    """The largest zero of the derivative of the Legendre polynomial P_n of the
    order n: the height of the free surface over L."""
    return float(np.max(Legendre.basis(order).deriv().roots().real))


class _Wave:
    """The amplitudes in time of one wave along the layer.

    `inertia` and `drag` are the matrices of the velocities, of the solid and, in
    a porous one, of the fluid relative to it, `stiffness` the one of the strains
    that go with them; `springs` holds the frequency and the modulus of every
    mechanism that relaxes with the first strain, and `square` is k^2."""

    def __init__(self, inertia, drag, stiffness, springs, square, start):
        self.inertia, self.stiffness = inertia, stiffness
        self.springs = springs
        self.start = np.asarray(start, dtype=float)
        count, mechanisms = len(inertia), len(springs)
        self.rate = 0.0
        if stiffness[0, 0] <= 0.0:
            # a fluid does not hold against its shear
            return
        # the strains times this rate have the size of the velocities
        self.rate = np.sqrt(square * stiffness[0, 0] / inertia[0, 0])
        inverse = np.linalg.inv(inertia)
        system = np.zeros((2 * count + mechanisms,) * 2)
        system[:count, :count] = -inverse @ drag
        system[:count, count : 2 * count] = -square / self.rate * inverse @ stiffness
        system[count : 2 * count, :count] = self.rate * np.eye(count)
        for index, (omega, modulus) in enumerate(springs, start=2 * count):
            system[:count, index] = square / self.rate * inverse[:, 0] * modulus
            system[index, count] = omega
            system[index, index] = -omega
        self.values, self.vectors = np.linalg.eig(system)
        state = np.zeros(2 * count + mechanisms)
        state[:count] = self.start
        self.shares = np.linalg.solve(self.vectors, state)

    def at(self, times):
        """The velocities, the strains and the strains of the mechanisms, by
        time."""
        times = np.asarray(times, dtype=float)
        count = len(self.start)
        if self.rate == 0.0:
            velocities = np.tile(self.start, (times.size, 1))
            strains = velocities * times[:, None]
            return velocities, strains, np.zeros((times.size, len(self.springs)))
        changes = np.exp(np.multiply.outer(times, self.values)) * self.shares
        state = (changes @ self.vectors.T).real
        strains = state[:, count:] / self.rate
        return state[:, :count], strains[:, :count], strains[:, count:]


class GradedLayer:
    """The layer with the shear modulus `mu`, the modulus `lam` and, if it has one,
    the `dispersion` of fault1d (Anelasticity, whose moduli are the unrelaxed ones
    then, or Porosity) in its middle, where L is `length`. It starts without a
    stress and with the velocities `shear` P_n along x and `pressure` P_n along z,
    of the polynomial of the order `order`."""

    def __init__(self, rho, mu, lam, dispersion, length, order, shear, pressure):
        self.shape = Legendre.basis(order, domain=(-length, length))
        self.slope = self.shape.deriv()
        self.length = length
        self.square = order * (order + 1) / length**2
        self.porosity = dispersion if hasattr(dispersion, "drag") else None
        self.relaxing = hasattr(dispersion, "p_coefficients")
        self.rho = rho
        bulk = lam + 2.0 * mu
        if self.porosity is not None:
            porosity = self.porosity
            alpha, storage = porosity.biot(lam + 2.0 / 3.0 * mu)
            inertia = np.array(
                (
                    (porosity.mixture, porosity.rho_fluid),
                    (porosity.rho_fluid, porosity.inertia),
                )
            )
            drag = np.diag((0.0, porosity.drag))
            coupling = alpha * storage
            # of the strain of the skeleton and of what flows into it, to the
            # stress and to the negative pressure
            self.lateral = np.array((lam + alpha * coupling, coupling))
            stiffnesses = (
                np.array(((mu, 0.0), (0.0, 0.0))),
                np.array(((bulk + alpha * coupling, coupling), (coupling, storage))),
            )
        else:
            inertia, drag = np.array(((rho,),)), np.zeros((1, 1))
            self.lateral = np.array((lam,))
            stiffnesses = (np.array(((mu,),)), np.array(((bulk,),)))
        springs = ([], [])
        if self.relaxing:
            springs = tuple(
                [(omega, modulus * share) for omega, share in shares]
                for modulus, shares in (
                    (mu, tuple(zip(dispersion.frequencies, dispersion.s_coefficients))),
                    (
                        bulk,
                        tuple(zip(dispersion.frequencies, dispersion.p_coefficients)),
                    ),
                )
            )
        self.waves = [
            _Wave(
                inertia,
                drag,
                stiffness,
                relaxing,
                self.square,
                (amplitude,) + (0.0,) * (len(inertia) - 1),
            )
            for stiffness, relaxing, amplitude in zip(
                stiffnesses, springs, (shear, pressure)
            )
        ]

    def modulus(self, z):
        """The moduli at the height `z`, over those of the middle."""
        return 1.0 - (z / self.length) ** 2

    def fields(self, z, times):
        """The quantities at the height `z` and the `times`, by their names in
        SeisSol, of a solid, a fluid and a porous solid."""
        times = np.asarray(times, dtype=float)
        shape, slope = self.shape(z), self.modulus(z) * self.slope(z)
        still = np.zeros(times.shape)
        fields = dict.fromkeys(("v2", "s_xy", "s_yz", "p", "v2_f"), still)
        (along, sheared, held), (across, strained, followed) = (
            wave.at(times) for wave in self.waves
        )
        shear, pressure = self.waves
        fields["v1"], fields["v3"] = along[:, 0] * shape, across[:, 0] * shape
        taken = [
            np.array([modulus for _, modulus in wave.springs]) for wave in self.waves
        ]
        fields["s_xz"] = slope * (sheared @ shear.stiffness[0] - held @ taken[0])
        fields["s_zz"] = slope * (
            strained @ pressure.stiffness[0] - followed @ taken[1]
        )
        fields["s_xx"] = fields["s_yy"] = slope * (
            strained @ self.lateral - followed @ (taken[1] - 2.0 * taken[0])
        )
        # of a fluid, which has no other stress
        fields["pprime"] = fields["s_zz"]
        if self.porosity is not None:
            fields["v1_f"], fields["v3_f"] = along[:, 1] * shape, across[:, 1] * shape
            fields["p"] = -slope * (strained @ pressure.stiffness[1])
        else:
            fields["v1_f"] = fields["v3_f"] = still
        return fields

    def energies(self, times, height, area):
        """The energies of the energy output (docs/energy-output.rst) and the
        momentum, at the `times`, of the area `area` of the layer between the
        surfaces at -`height` and `height`: their values, and what to hold a
        deviation against."""
        times = np.asarray(times, dtype=float)
        # the integrals of p^2 and of m (dp/dz)^2, which is k^2 p^2 by parts
        nodes, weights = np.polynomial.legendre.leggauss(self.shape.degree() + 1)
        weights = height * area * weights
        kinetic_share = float(weights @ self.shape(height * nodes) ** 2)
        strain_share = self.square * kinetic_share
        sums = {"kinetic": 0.0, "strain": 0.0}
        if self.relaxing:
            sums |= {"anelastic": 0.0, "dissipated": 0.0}
        for wave in self.waves:
            velocities, strains, followed = wave.at(times)
            moved = np.einsum("ti,ij,tj->t", velocities, wave.inertia, velocities)
            sums["kinetic"] = sums["kinetic"] + 0.5 * kinetic_share * moved
            relaxed = np.array(wave.stiffness)
            relaxed[0, 0] -= sum(modulus for _, modulus in wave.springs)
            stored = np.einsum("ti,ij,tj->t", strains, relaxed, strains)
            sums["strain"] = sums["strain"] + 0.5 * strain_share * stored
            for index, (omega, modulus) in enumerate(wave.springs):
                spring = strain_share * modulus * (strains[:, 0] - followed[:, index])
                spring = spring * (strains[:, 0] - followed[:, index])
                sums["anelastic"] = sums["anelastic"] + 0.5 * spring
                sums["dissipated"] = sums["dissipated"] + omega * spring
        solid = self.waves[0].stiffness[0, 0] > 0.0
        names = {
            "kinetic": "elastic_kinetic_energy",
            "strain": "elastic_strain_energy",
            "anelastic": "anelastic_strain_energy",
            "dissipated": "viscous_dissipation_rate",
        }
        if self.porosity is not None:
            names["kinetic"] = "poroelastic_kinetic_energy"
            names["strain"] = "poroelastic_strain_energy"
        elif not solid:
            names["kinetic"] = "acoustic_kinetic_energy"
            names["strain"] = "acoustic_potential_energy"
            names["anelastic"] = "anelastic_potential_energy"
        found = {
            names[name]: (values, float(np.max(np.abs(values))))
            for name, values in sums.items()
        }
        # the layer moves by an odd polynomial: its halves against each other
        density = self.waves[0].inertia[0, 0]
        speeds = [np.max(np.abs(wave.at(times)[0][:, 0])) for wave in self.waves]
        scale = density * float(weights @ np.abs(self.shape(height * nodes)))
        for axis in "XYZ":
            found[f"momentum{axis}"] = (np.zeros(times.shape), scale * max(speeds))
        return found


def self_test():
    """Checks the solution against the equations of motion and against the
    balance of its energies; returns the failed checks."""
    import fault1d

    failures = []

    def check(name, value, limit):
        ok = value <= limit
        print(f"[{'ok' if ok else 'FAILED'}] {name}: {value:.3g} (<= {limit:.3g})")
        if not ok:
            failures.append(name)

    order, height = 5, 50.0
    length = height / surface_of(order)
    check(
        "the surface of P_5",
        abs(surface_of(order) - np.sqrt((210.0 + np.sqrt(25200.0)) / 630.0)),
        1e-13,
    )
    anelasticity = fault1d.Anelasticity(120.0, 60.0, 50.0, 100.0, 3)
    porosity = fault1d.Porosity(
        2700.0, 1040.0, 0.2, 3.0, 6e-13, 1e-3, bulk_solid=8e10, bulk_fluid=2.5e9
    )
    media = {
        "elastic": (3.2e10, 3.1e10, None),
        "acoustic": (0.0, 3.1e10, None),
        "viscoelastic": (3.2e10, 3.1e10, anelasticity),
        "viscoacoustic": (0.0, 3.1e10, anelasticity),
        "poroelastic": (1.2e10, 1.0e10, porosity),
    }
    times = np.array([0.0, 1e-4, 1e-3, 7e-3, 2e-2])
    for name, (mu, lam, dispersion) in media.items():
        layer = GradedLayer(2700.0, mu, lam, dispersion, length, order, 0.1, -0.07)
        above = layer.fields(height, times)
        largest = max(
            float(np.max(np.abs(layer.fields(z, times)["s_zz"])))
            for z in np.linspace(-height, height, 11)
        )
        worst = max(
            float(np.max(np.abs(above[stress])))
            for stress in ("s_xx", "s_zz", "s_xz", "p")
        )
        check(f"{name}: the stress at the surface", worst / largest, 1e-12)

        # the momentum of a slice, by central differences in time and along z
        step, thickness, z = 1e-8, 1e-3, 23.0
        inertia = layer.waves[0].inertia[0]
        later = times[1:]
        before, after = (layer.fields(z, later + shift) for shift in (-step, step))
        below, over = (
            layer.fields(z + shift, later) for shift in (-thickness, thickness)
        )
        for moved, relative, stress in (("v1", "v1_f", "s_xz"), ("v3", "v3_f", "s_zz")):
            gained = inertia[0] * (after[moved] - before[moved])
            if len(inertia) > 1:
                gained = gained + inertia[1] * (after[relative] - before[relative])
            pulled = (over[stress] - below[stress]) / (2.0 * thickness)
            error = np.max(np.abs(gained / (2.0 * step) - pulled))
            scale = layer.square * height * largest
            check(f"{name}: the motion along {moved}", float(error) / scale, 1e-6)

        # nothing works on the layer: what it stores falls by what it loses
        now = layer.energies(times[1:], height, 1.0)
        first, second = (
            layer.energies(times[1:] + shift, height, 1.0) for shift in (-step, step)
        )
        stored = [
            energy
            for energy in now
            if not energy.startswith("momentum") and not energy.startswith("viscous")
        ]
        change = sum(second[energy][0] - first[energy][0] for energy in stored)
        change = change / (2.0 * step)
        lost = np.zeros(times[1:].shape)
        if "viscous_dissipation_rate" in now:
            lost = now["viscous_dissipation_rate"][0]
        if layer.porosity is not None:
            nodes, weights = np.polynomial.legendre.leggauss(24)
            for node, weight in zip(nodes, weights):
                here = layer.fields(height * node, times[1:])
                flow = here["v1_f"] ** 2 + here["v3_f"] ** 2
                lost = lost + height * weight * porosity.drag * flow
        total = sum(now[energy][1] for energy in stored)
        check(
            f"{name}: the balance of the energies",
            float(np.max(np.abs(change + lost))) / (total * 500.0),
            1e-6,
        )

    # by hand: a quarter of the period, after which only the stress is left
    layer = GradedLayer(2.0, 8.0, 0.0, None, length, order, 1.0, 0.0)
    quarter = 0.5 * np.pi / (np.sqrt(30.0) / length * 2.0)
    fields = layer.fields(17.0, [0.0, quarter, 2.0 * quarter])
    begin, middle, end = fields["v1"]
    check("the start", abs(begin - layer.shape(17.0)), 1e-14)
    check("after a quarter of the period", abs(middle), 1e-12)
    check("after half of the period", abs(end + begin), 1e-12)
    return failures


def main(argv=None):
    """The command line; returns 1 if a check fails."""
    import argparse
    import sys

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("self-test", help="check the solution by other means")
    args = parser.parse_args(argv)
    if args.command == "self-test":
        failures = self_test()
        if failures:
            print(f"{len(failures)} of the checks failed", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
