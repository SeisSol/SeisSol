# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""A solid that is sheared in its planes z = const., at a rate that stays the same.

This is the exact solution of the case sheared-gradient. The solid lies between
two walls x = const., which move along with it, and has no end along y and z.
Its velocity v2 = rate x strains it by

    eps_xy = rate t / 2,

and by nothing else, everywhere alike. Where it is isotropic, it answers with
the stress s_xy alone. The solid may vary along z as it likes, and s_xy with
it: such a stress has no divergence, and none of it acts on a plane z = const.,
so that the planes do not feel each other. So the velocity stays, and the
stress follows at each z from the material there,

    s_xy = rate (mu_R t + mu_U sum_l Y_l (1 - exp(-omega_l t)) / omega_l),

where the modulus mu_U relaxes by the shares Y_l at the frequencies omega_l,
down to mu_R = mu_U (1 - sum_l Y_l) (see fault1d.Anelasticity): each mechanism
is a spring of the modulus mu_U Y_l whose strain

    e_l = rate (1 - exp(-omega_l t)) / (2 omega_l)

a dashpot takes back. Without attenuation, s_xy = rate mu t.
"""

import numpy as np


class ShearedSolid:
    """The solid that has the medium `medium_at(z)` (fault1d.Medium, isotropic)
    at the height z, and is sheared at the rate `rate`, from a state without a
    stress on."""

    def __init__(self, medium_at, rate):
        self.medium_at = medium_at
        self.rate = rate

    def _springs(self, medium, times):
        """The modulus that has relaxed in the `medium` in the end, and by
        mechanism its frequency, the modulus of its spring and the strain of
        that at the `times`."""
        modulus = medium.stiffness[5, 5]
        dispersion = medium.dispersion
        if not hasattr(dispersion, "s_coefficients"):
            return modulus, []
        springs = [
            (
                omega,
                modulus * share,
                -0.5 * self.rate * np.expm1(-omega * times) / omega,
            )
            for omega, share in zip(dispersion.frequencies, dispersion.s_coefficients)
        ]
        return modulus - sum(spring for _, spring, _ in springs), springs

    def stress(self, z, times):
        """s_xy at the height `z` and the `times`."""
        times = np.asarray(times, dtype=float)
        relaxed, springs = self._springs(self.medium_at(z), times)
        stress = relaxed * self.rate * times
        for _, spring, strain in springs:
            stress = stress + 2.0 * spring * strain
        return stress

    def energies(self, times, extent, nodes=48):
        """The energies of the energy output (docs/energy-output.rst) and the
        momentum, at the `times`, in the box `extent`, which gives the ends
        along x, y and z: their values, and what to hold a deviation against.
        By Gauss-Legendre along z, along which the solid has to be smooth."""
        times = np.asarray(times, dtype=float)
        (left, right), (front, back), (bottom, top) = extent
        area = (right - left) * (back - front)
        # the means of |x|, x and x^2 between the walls
        first = 0.5 * (left + right)
        second = (left**2 + left * right + right**2) / 3.0
        largest = 0.5 * (right * abs(right) - left * abs(left)) / (right - left)
        sums, momentum, scale = {}, 0.0, 0.0
        for node, weight in zip(*np.polynomial.legendre.leggauss(nodes)):
            z = 0.5 * (bottom + top) + 0.5 * (top - bottom) * node
            medium = self.medium_at(z)
            volume = 0.5 * (top - bottom) * weight * area
            porosity = medium.porosity
            density = medium.rho if porosity is None else porosity.mixture
            relaxed, springs = self._springs(medium, times)
            kinetic, strain = medium.energy_names
            values = {
                kinetic: np.full(times.shape, 0.5 * density * self.rate**2 * second),
                strain: 0.5 * relaxed * (self.rate * times) ** 2,
            }
            if springs:
                values["anelastic_strain_energy"] = sum(
                    2.0 * spring * strain**2 for _, spring, strain in springs
                )
                values["viscous_dissipation_rate"] = sum(
                    4.0 * omega * spring * strain**2
                    for omega, spring, strain in springs
                )
            for name, value in values.items():
                sums[name] = sums.get(name, 0.0) + volume * value
            momentum += volume * density * self.rate * first
            scale += volume * density * abs(self.rate) * largest
        found = {
            name: (values, float(np.max(np.abs(values))))
            for name, values in sums.items()
        }
        still = np.zeros(times.shape)
        found["momentumX"] = found["momentumZ"] = (still, scale)
        found["momentumY"] = (still + momentum, scale)
        return found


def self_test():
    """Checks the solution against the relaxation of the modulus and against the
    work of the walls; returns the failed checks."""
    import fault1d

    failures = []

    def check(name, value, limit):
        ok = value <= limit
        print(f"[{'ok' if ok else 'FAILED'}] {name}: {value:.3g} (<= {limit:.3g})")
        if not ok:
            failures.append(name)

    def medium_at(z):
        values = {"rho": 2700.0 + 4.0 * z, "mu": 3.2e10 + 2.0e8 * z, "lambda": 3.1e10}
        values |= {"Qp": 100.0 + 1.2 * z, "Qs": 50.0 + 0.6 * z}
        return fault1d.medium_of({None: values}, None, (50.0, 100.0, 3))

    rate = 0.09
    solid = ShearedSolid(medium_at, rate)
    times = np.array([1e-4, 1e-3, 5e-3, 3e-2])

    # the modulus mu_U psi(s) answers to the strain rate / s of the rate `rate`
    worst = 0.0
    for z in (-40.0, 0.0, 25.0):
        medium = medium_at(z)

        def transform(s, medium=medium):
            relaxing = 1.0 + medium.dispersion.impedance_excess(s)
            return medium.stiffness[5, 5] * relaxing * rate / s**2

        exact = solid.stress(z, times)
        found = fault1d._talbot(transform, times)
        worst = max(worst, float(np.max(np.abs(found / exact - 1.0))))
    check("the stress by the relaxation of the modulus", worst, 1e-9)

    # the walls move against the stress, and what they do is stored or lost
    extent = ((-50.0, 50.0), (-30.0, 30.0), (-45.0, 45.0))
    nodes, weights = np.polynomial.legendre.leggauss(48)
    power = sum(
        45.0 * weight * 6000.0 * rate * solid.stress(45.0 * node, times)
        for node, weight in zip(nodes, weights)
    )
    step = 1e-4 * times
    before, after = (solid.energies(times + shift, extent) for shift in (-step, step))
    now = solid.energies(times, extent)
    stored = sum(
        (after[name][0] - before[name][0]) / (2.0 * step)
        for name in ("elastic_strain_energy", "anelastic_strain_energy")
    )
    balance = (stored + now["viscous_dissipation_rate"][0]) / power - 1.0
    check("the work of the walls", float(np.max(np.abs(balance))), 1e-7)

    # by hand: a cube of the side 2 m without attenuation, half a second at the rate 3 / s
    solid = ShearedSolid(lambda z: fault1d.Medium.isotropic(2.0, 5.0, 7.0), 3.0)
    energies = solid.energies([0.5], ((-1.0, 1.0),) * 3)
    for name, wanted in (
        ("elastic_kinetic_energy", 24.0),
        ("elastic_strain_energy", 45.0),
        ("momentumY", 0.0),
    ):
        check(f"{name} of a cube", abs(float(energies[name][0][0]) - wanted), 1e-12)
    check("the momentum of its halves", abs(energies["momentumY"][1] - 24.0), 1e-12)
    check("its stress", abs(float(solid.stress(0.3, 0.5)) - 7.5), 1e-12)
    if set(energies) != {
        "elastic_kinetic_energy",
        "elastic_strain_energy",
        "momentumX",
        "momentumY",
        "momentumZ",
    }:
        failures.append("the energies of an elastic solid")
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
