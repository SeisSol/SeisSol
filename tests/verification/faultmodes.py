#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Waves of a box with a slipping fault that are exact, and smooth in space and time.

The solutions of fault1d.py and antiplane.py start a rupture, or stop it, and what a
friction law does there has a kink in time, or a stress without a bound in space, so
that no method converges to them with more than a low order. Here, the fault slips all
the time, and everything is a product of sines, cosines and exponentials. That shows
the order of convergence of all that a fault does at once: the flux of its faces, the
prediction in time, the friction law, and local time stepping across them.

The box of the meshes faultskew288 and faultskew1152 is periodic along all axes, and
2 X = 1200 m long both across the fault x = 0 and along y. Nothing depends on z. With
r = X - |x|, a displacement along the fault that is odd in x and proportional to
sin(q r) or sinh(q r) vanishes at r = 0, where the period puts the two ends of the box
together; at the fault, it leaves a slip. In an elastic solid, such displacements are

    u_z = +-U sin(q r) cos(k y),                       antiplane, and
    u = grad(+-F(r) sin(k y)) + rot(G(r) cos(k y)),    in plane,

with the upper sign for x > 0, F ~ sinh(p r), G ~ cosh(q r), k = 2 pi / (2 X) and
p^2 = k^2 + g / c_p^2, q^2 = k^2 + g / c_s^2, if they grow or oscillate in time as
h'' = g h. The two amplitudes of the latter follow from the slip and from the normal
stress, which has to vanish at the fault, and g from what the friction does:

free        A fault without strength slips along both directions, and carries no shear
            stress: each of the modes above oscillates at a frequency of its own.
slide       A fault of the constant friction f slips along y while a standing P wave,
            even in x, changes its normal stress by N. The shear stress follows with
            -f N, which takes another P wave, odd in x. The slip rate stays positive by
            an oscillation of the box that does not depend on y; the in-plane mode of
            the free fault, which changes none of the stresses at the fault, lets it
            depend on y.
weakening   Linear slip weakening that has not reached its critical slip d_c: the
            strength falls by W = sigma (mu_s - mu_d) / d_c per slip. With the slip S
            of the waves, the initial shear stress mu_s sigma + W S(t = 0), and the
            shear stress -W S of the waves, the fault carries its strength at all
            times. A mode that does not depend on y grows as exp(g^(1/2) t) and keeps
            the slip rate positive; the in-plane mode oscillates on top of it.

A solid that attenuates P and S waves alike relaxes both of its moduli by the same
function of the time. So the waves keep their shapes, and h gives way to two functions,
v for the velocity and s for the stress, which start as h' and h do, and follow

    v' = g s,    s' = v - sum_l Y_l e_l,    e_l' = omega_l (v - e_l)

with the frequencies omega_l and the coefficients Y_l of fault1d.Anelasticity. The
memory variables e_l start with zero, as those of SeisSol do. The stress of weakening
would no longer go with its slip, so that this problem is left to an elastic solid.

In a porous medium (de la Puente et al., 2008; see fault1d.Porosity), a standing P or S
wave with the displacement U(x, y) e(t) of the rock comes with one U(x, y) J(t) of the
pore fluid relative to it, and both follow a linear system of their own (see
PorousRock). P and S waves differ in it, so that the in-plane mode, which takes both
together, is none of these waves, and is left out. The fault carries the effective
normal stress, s_xx + p. In free, it slips along y by an oscillation of the box that
does not depend on y, and the standing P wave that is even in x adds the pressure. In
slide, the P wave that is odd in x starts such that its shear stress follows -f times
the effective normal stress of the other one.

    python3 faultmodes.py write DIRECTORY MATERIAL    the easi files of the cases
    python3 faultmodes.py self-test
"""

import argparse
import math
import sys
from pathlib import Path
from typing import NamedTuple

# half the length of the box across the fault, and its length along y
X, LENGTH = 600.0, 1200.0
K = 2.0 * math.pi / LENGTH

# the end of the runs, 500 steps of 2^-12 s: none of the waves has its slip rate or its stresses
# pass through zero there
END = 0.1220703125

QUANTITIES = ("s_xx", "s_yy", "s_zz", "s_xy", "s_yz", "s_xz", "v1", "v2", "v3")
POROUS_QUANTITIES = ("p", "v1_f", "v2_f", "v3_f")

# the derivative of f(k t) is sign k g(k t), by f: (g, sign)
DERIVATIVES = {
    "sin": ("cos", 1.0),
    "cos": ("sin", -1.0),
    "sinh": ("cosh", 1.0),
    "cosh": ("sinh", 1.0),
    "exp": ("exp", 1.0),
}
CONSTANT = ("cos", 0.0)


class Evolution(NamedTuple):
    """The function row . y(t) of the time, for y' = matrix y and y(0) = start."""

    matrix: tuple
    start: tuple
    row: tuple

    def value(self, t):
        import numpy as np

        rates, modes = np.linalg.eig(np.array(self.matrix))
        weights = np.linalg.solve(modes, np.array(self.start, dtype=complex))
        weights = weights * (np.array(self.row) @ modes)
        return np.real(np.exp(np.multiply.outer(t, rates)) @ weights)

    def derivative(self):
        import numpy as np

        return self._replace(row=tuple(np.array(self.row) @ np.array(self.matrix)))


class Term(NamedTuple):
    """The product of a factor, the sign of x if it is odd in x, and of a function of
    r = X - |x|, one of y and one of the time, each given by its name and by the number
    that multiplies its argument; that of the time may be an Evolution."""

    factor: float
    odd: bool
    across: tuple
    along: tuple
    time: tuple


def scaled(factor, terms):
    return [term._replace(factor=factor * term.factor) for term in terms]


def combined(terms):
    """The terms with one for every product; what cancels but for rounding is left out."""
    sums, sizes = {}, {}
    for term in terms:
        product = term[1:]
        sums[product] = sums.get(product, 0.0) + term.factor
        sizes[product] = max(sizes.get(product, 0.0), abs(term.factor))
    return [
        Term(factor, *product)
        for product, factor in sums.items()
        if abs(factor) > 1e-14 * sizes[product]
    ]


def fixed(terms, argument, value):
    """The terms at one value of one of their arguments."""
    result = []
    for term in terms:
        function = getattr(term, argument)
        if isinstance(function, Evolution):
            factor = term.factor * float(function.value(value))
        else:
            name, number = function
            factor = term.factor * getattr(math, name)(number * value)
        result.append(term._replace(factor=factor, **{argument: CONSTANT}))
    return result


def jump(terms):
    """The terms of the difference across the fault, from x < 0 to x > 0, which the
    even ones do not have."""
    odd = [term._replace(odd=False) for term in terms if term.odd]
    return scaled(2.0, fixed(odd, "across", X))


def _derived(terms, argument):
    result = []
    for term in terms:
        name, number = getattr(term, argument)
        other, sign = DERIVATIVES[name]
        if number != 0.0:
            result.append(
                term._replace(
                    factor=sign * number * term.factor, **{argument: (other, number)}
                )
            )
    return result


def d_dx(terms):
    # r falls where |x| grows
    return [
        term._replace(factor=-term.factor, odd=not term.odd)
        for term in _derived(terms, "across")
    ]


def d_dy(terms):
    return _derived(terms, "along")


def d_dt(terms):
    result = [term for term in terms if not isinstance(term.time, Evolution)]
    return _derived(result, "time") + [
        term._replace(time=term.time.derivative())
        for term in terms
        if isinstance(term.time, Evolution)
    ]


def evaluate(terms, r, y, t, side):
    """The sum of the terms, at points whose x has the sign `side`; numbers or arrays."""
    import numpy as np

    total = np.zeros(np.broadcast(r, y, t, side).shape)
    for term in terms:
        value = term.factor * (side if term.odd else 1.0)
        for function, argument in zip(term[2:], (r, y, t)):
            if isinstance(function, Evolution):
                value = value * function.value(argument)
            else:
                name, number = function
                value = value * getattr(np, name)(number * np.asarray(argument))
        total = total + value
    return total


# --------------------------------------------------------------------------
# media
# --------------------------------------------------------------------------


def _stresses(displacement, dilatational, mu):
    """The terms of the stresses that the strain of a displacement leaves, which does not
    depend on z: `dilatational` maps the terms of its dilatation to a stress along all
    axes, and mu is the shear modulus."""
    u_x, u_y, u_z = displacement
    e_xx, e_yy = d_dx(u_x), d_dy(u_y)
    dilatation = dilatational(e_xx + e_yy)
    return {
        "s_xx": dilatation + scaled(2.0 * mu, e_xx),
        "s_yy": dilatation + scaled(2.0 * mu, e_yy),
        "s_zz": dilatation,
        "s_xy": scaled(mu, d_dy(u_x) + d_dx(u_y)),
        "s_yz": scaled(mu, d_dy(u_z)),
        "s_xz": scaled(mu, d_dx(u_z)),
    }


class Solid:
    """An isotropic solid, by its density and its moduli; one that attenuates, by the
    moduli that it has at once, and by the relaxation frequency and the coefficient of
    each of its mechanisms, which are the same for P and S waves."""

    quantities = QUANTITIES

    def __init__(self, rho, mu, lambda_, mechanisms=()):
        self.rho, self.mu, self.lambda_ = rho, mu, lambda_
        self.mechanisms = tuple(mechanisms)
        self.cs = math.sqrt(mu / rho)
        self.cp = math.sqrt((lambda_ + 2.0 * mu) / rho)

    def _evolution(self, oscillation, row):
        """The solution of the system above that starts as an oscillation of the
        displacement does, as (v, frequency s, e_1, ...)."""
        name, frequency = oscillation
        start = {"cos": (0.0, frequency), "sin": (frequency, 0.0)}[name]
        none = len(self.mechanisms) * (0.0,)
        matrix = [
            (0.0, -frequency) + none,
            (frequency, 0.0) + tuple(-frequency * y for _, y in self.mechanisms),
        ]
        for index, (omega, _) in enumerate(self.mechanisms):
            memory = [0.0] * len(self.mechanisms)
            memory[index] = -omega
            matrix.append((omega, 0.0, *memory))
        return Evolution(tuple(matrix), start + none, row(frequency) + none)

    def fields(self, displacement):
        """The terms of the stresses and of the velocities of a displacement along x, y
        and z that does not depend on z."""
        moving, straining = [d_dt(terms) for terms in displacement], displacement
        if self.mechanisms:
            moving, straining = (
                [
                    [
                        term._replace(time=self._evolution(term.time, row))
                        for term in terms
                    ]
                    for terms in displacement
                ]
                for row in (
                    lambda _: (1.0, 0.0),
                    lambda frequency: (0.0, 1.0 / frequency),
                )
            )
        result = _stresses(
            straining, lambda terms: scaled(self.lambda_, terms), self.mu
        )
        result.update(zip(("v1", "v2", "v3"), moving))
        return {quantity: combined(terms) for quantity, terms in result.items()}


class PorousRock:
    """A porous rock with its pore fluid, by the parameters of SeisSol's porous medium,
    given as in a material file. With the displacements U e of the rock and U J of the
    fluid relative to it, and div U = D, its stress and its pressure are

        sigma = 2 mu e eps(U) + (lambda e + alpha M (alpha e + J)) D 1,
        p = -M (alpha e + J) D,

    with the moduli lambda and mu of the drained rock, Biot's coefficient alpha and the
    storage modulus M. For the momentum of both, see fault1d.Porosity."""

    quantities = QUANTITIES + POROUS_QUANTITIES

    def __init__(self, values):
        import numpy as np

        self.mu, self.lambda_ = values["mu"], values["lambda"]
        porosity, fluid = values["porosity"], values["rho_fluid"]
        self.rho = (1.0 - porosity) * values["rho"] + porosity * fluid
        # the momentum of the mixture and of the fluid, by the velocities of rock and fluid
        self.masses = np.array(
            [[self.rho, fluid], [fluid, fluid * values["tortuosity"] / porosity]]
        )
        self.drag = values["viscosity"] / values["permeability"]
        drained = (self.lambda_ + 2.0 * self.mu / 3.0) / values["bulk_solid"]
        self.alpha = 1.0 - drained
        self.storage = values["bulk_solid"] / (
            1.0
            - porosity
            - drained
            + porosity * values["bulk_solid"] / values["bulk_fluid"]
        )
        # the speeds of slow waves, whose fluid moves with the rock
        self.cs = math.sqrt(self.mu / self.rho)
        self.cp = math.sqrt(
            (self.lambda_ + 2.0 * self.mu + self.alpha**2 * self.storage) / self.rho
        )

    def matrix(self, square, frequency, has_dilatation):
        """The matrix of the system of (e', J', frequency e, frequency J) for a P wave or
        an S wave, the one with a dilatation, whose shape has a Laplacian of `square`
        times itself."""
        import numpy as np

        # the force on the mixture and on the fluid by e and J
        if has_dilatation:
            coupling = self.alpha * self.storage
            stiffness = np.array(
                [
                    [self.lambda_ + 2.0 * self.mu + self.alpha * coupling, coupling],
                    [coupling, self.storage],
                ]
            )
        else:
            stiffness = np.diag([self.mu, 0.0])
        forces = np.hstack([np.diag([0.0, -self.drag]), square / frequency * stiffness])
        return np.vstack(
            [
                np.linalg.solve(self.masses, forces),
                frequency * np.eye(2, 4),
            ]
        )

    def standing(self, shape, start):
        """The terms of the quantities of a standing wave whose displacement has the shape
        `shape`, a function of r and y with one wave number along either, and that starts
        with `start` = (e', J', frequency e, frequency J)."""
        dilatation = combined(d_dx(shape[0]) + d_dy(shape[1]))
        # the same Laplacian for all of its terms
        term = next(term for terms in shape for term in terms)
        square = -(term.across[1] ** 2 + term.along[1] ** 2)
        frequency = math.sqrt(-square) * (self.cp if dilatation else self.cs)
        matrix = self.matrix(square, frequency, bool(dilatation))
        system = Evolution(
            tuple(map(tuple, matrix.tolist())), tuple(map(float, start)), ()
        )

        def timed(terms, *row):
            return [term._replace(time=system._replace(row=row)) for term in terms]

        coupling = self.alpha * self.storage
        result = _stresses(
            [timed(terms, 0.0, 0.0, 1.0 / frequency, 0.0) for terms in shape],
            lambda terms: timed(
                terms,
                0.0,
                0.0,
                (self.lambda_ + self.alpha * coupling) / frequency,
                coupling / frequency,
            ),
            self.mu,
        )
        result["p"] = timed(
            dilatation, 0.0, 0.0, -coupling / frequency, -self.storage / frequency
        )
        for index, terms in enumerate(shape, 1):
            result[f"v{index}"] = timed(terms, 1.0, 0.0, 0.0, 0.0)
            result[f"v{index}_f"] = timed(terms, 0.0, 1.0, 0.0, 0.0)
        return {quantity: combined(result[quantity]) for quantity in self.quantities}


def _harmonic(square, even):
    """The even or the odd solution of f'' = square f, by its name and the number in its
    argument."""
    names = ("cosh", "sinh") if square > 0.0 else ("cos", "sin")
    return names[0 if even else 1], math.sqrt(abs(square))


def _in_time(growth):
    """A function of the time that solves h'' = growth h and starts with one."""
    if growth > 0.0:
        return ("exp", math.sqrt(growth))
    return ("cos", math.sqrt(-growth))


def _at_start(terms, y=0.0):
    """What the terms give on the fault, where x > 0, at y and at the start."""
    return float(evaluate(terms, X, y, 0.0, 1.0))


def antiplane(solid, slip, growth):
    """The antiplane mode of this slip at y = 0 at the start."""
    shape = Term(
        1.0,
        True,
        _harmonic(K**2 + growth / solid.cs**2, False),
        ("cos", K),
        _in_time(growth),
    )
    return [], [], scaled(slip / _at_start(jump([shape])), [shape])


def in_plane(solid, slip, growth):
    """The in-plane mode of this slip at y = 0 at the start, without a normal stress on
    the fault, and the shear stress it leaves there at y = 0 at the start."""

    def potentials(pressure, shear):
        # rot along the plane: (d/dy, -d/dx) of the potential along z
        phi = [
            Term(
                pressure,
                True,
                _harmonic(K**2 + growth / solid.cp**2, False),
                ("sin", K),
                _in_time(growth),
            )
        ]
        psi = [
            Term(
                shear,
                False,
                _harmonic(K**2 + growth / solid.cs**2, True),
                ("cos", K),
                _in_time(growth),
            )
        ]
        return d_dx(phi) + d_dy(psi), d_dy(phi) + scaled(-1.0, d_dx(psi)), []

    # the normal stress goes with sin(k y)
    normal = [
        _at_start(solid.fields(potentials(*unit))["s_xx"], 0.25 * LENGTH)
        for unit in ((1.0, 0.0), (0.0, 1.0))
    ]
    ratio = -normal[0] / normal[1]
    amplitude = slip / _at_start(jump(potentials(1.0, ratio)[1]))
    mode = potentials(amplitude, amplitude * ratio)
    return mode, _at_start(solid.fields(mode)["s_xy"])


def _root(function, low, high):
    """The root of a function that changes its sign once between the two."""
    sign = function(low) > 0.0
    if (function(high) > 0.0) == sign:
        raise ArithmeticError("no change of the sign between the two ends")
    while True:
        middle = 0.5 * (low + high)
        if middle in (low, high):
            return middle
        if (function(middle) > 0.0) == sign:
            low = middle
        else:
            high = middle


def in_plane_growth(solid, weakening):
    """h'' / h of the in-plane mode with the lowest frequency of a fault whose strength
    falls by `weakening` per slip."""
    # in units of (c_s k)^2, away from the poles; a fault without strength has -0.77
    low, high = -0.9, -0.5
    unit = (solid.cs * K) ** 2
    return unit * _root(
        lambda growth: in_plane(solid, 1.0, growth * unit)[1] + weakening, low, high
    )


def together(*displacements):
    """The sum of displacements."""
    return tuple(
        [term for terms in part for term in terms] for part in zip(*displacements)
    )


class Problem(NamedTuple):
    """The waves of a problem, as the terms of each quantity, and the friction of its
    fault."""

    waves: dict
    # the effective normal stress on the fault before the waves, in compression
    pressure: float
    static_friction: float
    dynamic_friction: float
    critical_slip: float
    # the pore pressure of a porous medium on the fault before the waves
    pore_pressure: float = 0.0
    # the terms of the slip along y, where the strength falls with it
    slip: tuple = ()

    def weakening(self):
        """By how much the strength falls per slip."""
        drop = self.pressure * (self.static_friction - self.dynamic_friction)
        return drop / self.critical_slip

    def on_fault(self, quantity, y, t):
        """The slip along y ("slip-y") or the slip rate along y or z ("rate-y",
        "rate-z"), or what the waves have there: the effective normal stress ("normal")
        or a quantity."""
        if quantity == "slip-y":
            terms = self.slip
        elif quantity in ("rate-y", "rate-z"):
            terms = jump(self.waves["v2" if quantity == "rate-y" else "v3"])
        elif quantity == "normal":
            terms = self.waves["s_xx"] + self.waves.get("p", [])
        else:
            terms = self.waves[quantity]
        return evaluate(terms, X, y, t, 1.0)

    def initial_stress(self):
        """The terms of the shear stress along y on the fault before the waves."""
        strength = self.static_friction * self.pressure
        return combined(
            [Term(strength, False, CONSTANT, CONSTANT, CONSTANT)]
            + scaled(self.weakening(), fixed(self.slip, "time", 0.0))
        )


def _p_wave(amplitude, odd, time=CONSTANT):
    """The displacement of a standing P wave with a wavelength of 2 X along x and y."""
    shape = "sin" if odd else "cos"
    potential = [Term(amplitude, odd, (shape, math.pi / X), (shape, K), time)]
    return d_dx(potential), d_dy(potential), []


def _porous_waves(rock):
    """The standing P wave that is even in x, whose largest displacement is 2 cm, and an
    oscillation of the box along y that does not depend on y, and leaves no shear stress on
    the fault, as cos(q X) = 0. The phase of the latter is such that its slip rate is about
    the same at the start and at the end, and larger in between."""
    pressing = rock.standing(
        _p_wave(0.02 / math.hypot(math.pi / X, K), False),
        (0.0, 0.0, rock.cp * math.hypot(math.pi / X, K), 0.0),
    )
    shape = [Term(0.05, True, ("sin", 0.5 * math.pi / X), CONSTANT, CONSTANT)]
    frequency = 0.5 * math.pi / X * rock.cs
    phase = 0.5 * (math.pi - frequency * END)
    sway = rock.standing(
        ([], shape, []),
        (
            frequency * math.sin(phase),
            0.0,
            -frequency * math.cos(phase),
            0.0,
        ),
    )
    return pressing, sway


def _added(*waves):
    """The sum of the terms of several waves, by quantity."""
    return {
        quantity: combined([term for wave in waves for term in wave[quantity]])
        for quantity in waves[0]
    }


def free(medium):
    # the lowest frequency: no shear stress at the fault, as cos(q X) = 0
    across = 0.5 * math.pi / X
    if isinstance(medium, PorousRock):
        shape = [Term(0.05, True, ("sin", across), ("cos", K), CONSTANT)]
        frequency = math.hypot(across, K) * medium.cs
        waves = _added(
            medium.standing(([], [], shape), (0.0, 0.0, frequency, 0.0)),
            *_porous_waves(medium),
        )
        return Problem(waves, 5.0e7, 0.0, 0.0, 1.0, pore_pressure=1.0e7)

    waves = together(
        antiplane(medium, 0.1, -(medium.cs**2) * (across**2 + K**2)),
        in_plane(medium, 0.1, in_plane_growth(medium, 0.0))[0],
    )
    return Problem(medium.fields(waves), 1.0e6, 0.0, 0.0, 1.0)


def _following(rock, pressing, friction):
    """The standing P wave that is odd in x and whose shear stress on the fault is
    -friction times the effective normal stress of the wave `pressing` at all times. Both
    solve the same system y' = M y; so the shear stress a . y and the stress b . y' of the
    other one are the same at all times if a M^n y = b M^n y' at the start for n < 4."""
    import numpy as np

    def on_fault(terms):
        """The row of the sum of the terms at y = 0, all of which solve one system."""
        terms = fixed(fixed(terms, "across", X), "along", 0.0)
        return sum(term.factor * np.array(term.time.row) for term in terms)

    def derivatives(row):
        rows = [row]
        while len(rows) < len(row):
            rows.append(rows[-1] @ matrix)
        return np.array(rows)

    system = pressing["s_xx"][0].time
    # in units of the frequency of the wave
    matrix = np.array(system.matrix) / system.matrix[2][0]
    shape = _p_wave(1.0, True)
    shear = on_fault(rock.standing(shape, system.start)["s_xy"])
    normal = on_fault(pressing["s_xx"] + pressing["p"])
    start = np.linalg.solve(
        derivatives(shear), -friction * derivatives(normal) @ np.array(system.start)
    )
    return rock.standing(shape, start)


def slide(medium):
    friction = 0.6
    if isinstance(medium, PorousRock):
        pressing, sway = _porous_waves(medium)
        waves = _added(pressing, _following(medium, pressing, friction), sway)
        return Problem(waves, 5.0e7, friction, friction, 1.0, pore_pressure=1.0e7)

    across = math.pi / X
    oscillation = ("cos", medium.cp * math.hypot(across, K))
    # the largest displacement of the P wave is 2 cm
    pressing = _p_wave(0.02 / math.hypot(across, K), False, oscillation)
    following = _p_wave(1.0, True, oscillation)
    size = -friction * _at_start(medium.fields(pressing)["s_xx"])
    size /= _at_start(medium.fields(following)["s_xy"])
    # a box that oscillates along y with cos(q X) = 0; the slip rate is the same at the
    # start and at the end, and larger in between
    rate = 0.5 * math.pi / X
    phase = 0.5 * (math.pi - medium.cs * rate * END)
    sway = [
        Term(factor, True, ("sin", rate), CONSTANT, (name, medium.cs * rate))
        for name, factor in (("cos", -math.cos(phase)), ("sin", math.sin(phase)))
    ]
    waves = together(
        pressing,
        [scaled(size, terms) for terms in following],
        ([], scaled(0.05, sway), []),
        in_plane(medium, 0.02, in_plane_growth(medium, 0.0))[0],
    )
    return Problem(medium.fields(waves), 5.0e7, friction, friction, 1.0)


def weakening(solid):
    # the mode that does not depend on y grows by a factor of e in a fifth of a second
    growth = 5.0
    decay = growth / solid.cs
    falls = 0.5 * solid.mu * decay / math.tanh(decay * X)
    shape = [Term(1.0, True, ("sinh", decay), CONSTANT, ("exp", growth))]
    waves = together(
        ([], scaled(0.1 / _at_start(jump(shape)), shape), []),
        in_plane(solid, 0.02, in_plane_growth(solid, falls))[0],
    )
    static, dynamic, critical_slip = 0.6, 0.5, 1.0
    pressure = falls * critical_slip / (static - dynamic)
    return Problem(
        solid.fields(waves),
        pressure,
        static,
        dynamic,
        critical_slip,
        slip=tuple(jump(waves[1])),
    )


PROBLEMS = {"free": free, "slide": slide, "weakening": weakening}


def problems_of(medium):
    """The problems that a medium has: weakening is one of an elastic solid."""
    elastic = isinstance(medium, Solid) and not medium.mechanisms
    return [name for name in PROBLEMS if elastic or name != "weakening"]


def medium_of(material, attenuation=None):
    """The medium of group 1 of a material file of the cases; in a build with anelastic
    mechanisms, `attenuation` gives FreqCentral, FreqRatio and their number."""
    import fault1d

    maps = fault1d.read_constant_maps(material)
    values = {**maps.get(None, {}), **maps.get(1, {})}
    if "porosity" in values:
        return PorousRock(values)
    medium = fault1d.medium_of(maps, 1, attenuation)
    if not medium.is_isotropic():
        raise fault1d.Unsupported("the waves take an isotropic medium")
    mechanisms = ()
    if medium.dispersion is not None:
        if values["Qp"] != values["Qs"]:
            raise fault1d.Unsupported("the waves take the same attenuation for P and S")
        mechanisms = zip(
            medium.dispersion.frequencies.tolist(),
            medium.dispersion.s_coefficients.tolist(),
        )
    return Solid(
        medium.rho,
        float(medium.stiffness[3, 3]),
        float(medium.stiffness[0, 1]),
        mechanisms,
    )


# --------------------------------------------------------------------------
# the easi files
# --------------------------------------------------------------------------


def _lua(quantities):
    """The lines of an easi component that evaluates terms at the start, given by the
    names of their sums."""
    functions, sums = {}, {}

    def value(prefix, argument, function):
        """The variable of a function of r or y, each of which is computed once, as a
        factor of a product; none for a constant."""
        if function == CONSTANT:
            return []
        names = functions.setdefault((prefix, argument), {})
        return [names.setdefault(function, f"{prefix}{len(names)}")]

    for quantity, terms in quantities.items():
        products = [
            [repr(term.factor)]
            + (["side"] if term.odd else [])
            + value("a", "r", term.across)
            + value("b", 'x["y"]', term.along)
            for term in combined(fixed(terms, "time", 0.0))
        ]
        sums[quantity] = " + ".join(map(" * ".join, products)) or "0.0"

    # (math.sinh and math.cosh are gone since Lua 5.3)
    written = {
        "sinh": "0.5 * (math.exp({0}) - math.exp(-{0}))",
        "cosh": "0.5 * (math.exp({0}) + math.exp(-{0}))",
    }
    lines = ["function f(x)"]
    if ("a", "r") in functions:
        lines += [
            "  local side = 1.0",
            '  if x["x"] < 0.0 then side = -1.0 end',
            f'  local r = {X!r} - math.abs(x["x"])',
        ]
    for (_, argument), names in functions.items():
        for (name, number), local in names.items():
            text = written.get(name, f"math.{name}({{0}})")
            lines.append(
                f"  local {local} = " + text.format(f"{number!r} * {argument}")
            )
    lines.append("  return {")
    lines += [f"    {quantity} = {text}," for quantity, text in sums.items()]
    lines += ["  }", "end"]
    return [
        "!LuaMap",
        f"returns: [{', '.join(quantities)}]",
        "function: |",
    ] + ["  " + line for line in lines]


def write(directory, medium):
    """Write the state at the start and the fault of every problem that the medium has, as
    faultmodes-<problem>-{initial,fault}.yaml."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    for name in problems_of(medium):
        problem = PROBLEMS[name](medium)
        constant = {
            f"{kind}_{axes}": 0.0
            for kind in ("s", "nuc")
            for axes in ("xx", "yy", "zz", "xy", "yz", "xz")
        }
        del constant["s_xy"]
        # the stress is the total one, of the rock and of the pore fluid
        constant["s_xx"] = -problem.pressure - problem.pore_pressure
        if "p" in medium.quantities:
            constant.update(p=problem.pore_pressure, nuc_p=0.0)
        constant["mu_s"] = problem.static_friction
        constant["mu_d"] = problem.dynamic_friction
        constant["d_c"] = problem.critical_slip
        constant["cohesion"] = 0.0
        stress = _lua({"s_xy": problem.initial_stress()})
        files = {
            "initial": _lua(problem.waves),
            "fault": ["!Switch", "[s_xy]: " + stress[0]]
            + ["  " + line for line in stress[1:]]
            + [f"[{', '.join(constant)}]: !ConstantMap", "  map:"]
            + [f"    {key}: {value!r}" for key, value in constant.items()],
        }
        for kind, lines in files.items():
            (directory / f"faultmodes-{name}-{kind}.yaml").write_text(
                "\n".join(lines) + "\n", encoding="utf-8"
            )


# --------------------------------------------------------------------------
# the errors of a run
# --------------------------------------------------------------------------


def _norm(values):
    """The root of the sum of the mean squares of arrays."""
    import numpy as np

    return math.sqrt(sum(float(np.mean(np.square(value))) for value in values))


def cell_errors(problem, time, points, attributes):
    """The errors of the velocities and of the stresses that an output of the wave field
    has at its points, given by its attributes, a value per point each: as root mean
    squares over the points, relative to the waves; in a porous medium, those of the pore
    pressure and of the velocity of the fluid relative to the rock as well."""
    import numpy as np

    r, side = X - np.abs(points[:, 0]), np.where(points[:, 0] < 0.0, -1.0, 1.0)
    waves = {
        quantity: evaluate(terms, r, points[:, 1], time, side)
        for quantity, terms in problem.waves.items()
    }
    groups = {"velocity": QUANTITIES[6:], "stress": QUANTITIES[:6]}
    if "p" in waves:
        groups["pore-pressure"] = POROUS_QUANTITIES[:1]
        groups["fluid-velocity"] = POROUS_QUANTITIES[1:]
    return {
        name: _norm(attributes[q] - waves[q] for q in group)
        / _norm(waves[q] for q in group)
        for name, group in groups.items()
    }


def fault_errors(problem, time, points, attributes):
    """The errors of the slip rate and of the traction that an elementwise output of the
    fault has at its points, in the same way, relative to the slip rate and to the
    stresses of the waves there. The output takes the friction coefficient from the
    quadrature point next to each of its points; where that changes along the fault, this
    leaves an error of the first order in the shear stress, so that the normal stress
    stands alone."""
    y = points[:, 1]

    def difference(columns):
        return _norm(
            attributes[column] - sign * problem.on_fault(quantity, y, time)
            for column, sign, quantity in columns
        )

    # the fault strikes along -y and dips along -z, seen from the reference point at x < 0
    slip_rate = (("SRs", -1.0, "rate-y"), ("SRd", -1.0, "rate-z"))
    shear = (("T_s", -1.0, "s_xy"), ("T_d", -1.0, "s_xz"))
    normal = (("P_n", 1.0, "s_xx"),)
    if problem.weakening() > 0.0:
        name, traction = "normal-stress", normal
    else:
        name, traction = "traction", shear + normal
    stresses = [problem.on_fault(quantity, y, time) for quantity in QUANTITIES[:6]]
    return {
        "slip-rate": difference(slip_rate)
        / _norm(problem.on_fault(quantity, y, time) for _, _, quantity in slip_rate),
        # (the shear stresses count twice in the norm of the tensor)
        name: difference(traction) / _norm(stresses + stresses[3:]),
    }


# --------------------------------------------------------------------------
# self test
# --------------------------------------------------------------------------


def _largest(values):
    import numpy as np

    return float(np.max(np.abs(values)))


class _Probe:
    """The waves of a problem at random points and times, and their derivatives by central
    differences of the fourth order, which are independent of the terms."""

    SPACE, TIME = 0.5, 1.0e-4

    def __init__(self, waves, count=400):
        import numpy as np

        generator = np.random.default_rng(1)
        self.waves = waves
        self.r = generator.uniform(1.0, X - 1.0, count)
        self.y = generator.uniform(-0.5 * LENGTH, 0.5 * LENGTH, count)
        self.t = generator.uniform(0.0, END, count)
        self.side = generator.choice([-1.0, 1.0], count)

    def value(self, quantity, t=None):
        t = self.t if t is None else t
        return evaluate(self.waves[quantity], self.r, self.y, t, self.side)

    def size(self, quantities):
        return max(_largest(self.value(quantity)) for quantity in quantities)

    def derivative(self, quantity, axis, t=None):
        if axis == "z":
            return 0.0
        step = self.TIME if axis == "t" else self.SPACE
        total = 0.0
        for shift, weight in ((1, 8.0), (-1, -8.0), (2, -1.0), (-2, 1.0)):
            point = [self.r, self.y, self.t if t is None else t]
            # x = side (X - r)
            delta = shift * step * (-self.side if axis == "x" else 1.0)
            point["xyt".index(axis)] = point["xyt".index(axis)] + delta
            total = total + weight * evaluate(self.waves[quantity], *point, self.side)
        return total / (12.0 * step)

    def stress(self, axes):
        """The name of a component of the stress."""
        return "s_" + "".join(sorted(axes))

    def divergence_of_stress(self, axis):
        return sum(self.derivative(self.stress(axis + other), other) for other in "xyz")

    def divergence(self, prefix="v", suffix="", t=None):
        return sum(
            self.derivative(f"{prefix}{index}{suffix}", axis, t)
            for index, axis in enumerate("xyz", 1)
        )

    def strain_rate(self, axes, t=None):
        first, second = ("xyz".index(axis) + 1 for axis in axes)
        return 0.5 * (
            self.derivative(f"v{first}", axes[1], t)
            + self.derivative(f"v{second}", axes[0], t)
        )


def _solid_laws(solid, probe):
    """What the momentum and Hooke's law leave, relative to the waves: the latter for the
    stress at a time, by the strain rates before, which the relaxation of the moduli
    weighs."""
    import numpy as np

    speed, stress = probe.size(QUANTITIES[6:]), probe.size(QUANTITIES[:6])
    for index, axis in enumerate("xyz", 1):
        rest = solid.rho * probe.derivative(f"v{index}", "t")
        rest = rest - probe.divergence_of_stress(axis)
        yield f"momentum along {axis}", _largest(rest) * END / (solid.rho * speed)
    nodes, weights = np.polynomial.legendre.leggauss(24)
    for axes in ("xx", "yy", "zz", "xy", "yz", "xz"):
        rest = probe.value(f"s_{axes}") - probe.value(f"s_{axes}", 0.0)
        for node, weight in zip(nodes, weights):
            before = 0.5 * (1.0 + node) * probe.t
            relaxed = 1.0 - sum(
                coefficient * (1.0 - np.exp(-frequency * before))
                for frequency, coefficient in solid.mechanisms
            )
            t = probe.t - before
            rate = 2.0 * solid.mu * probe.strain_rate(axes, t)
            if axes[0] == axes[1]:
                rate = rate + solid.lambda_ * probe.divergence(t=t)
            rest = rest - 0.5 * weight * probe.t * relaxed * rate
        yield f"Hooke's law of s_{axes}", _largest(rest) / stress


def _porous_laws(rock, probe):
    """What Biot's equations leave, relative to the waves (see fault1d.Porosity)."""
    speed, stress = probe.size(QUANTITIES[6:]), probe.size(QUANTITIES[:6])
    (mixture, coupling), (_, fluid) = rock.masses
    for index, axis in enumerate("xyz", 1):
        rock_rate = probe.derivative(f"v{index}", "t")
        fluid_rate = probe.derivative(f"v{index}_f", "t")
        rest = mixture * rock_rate + coupling * fluid_rate
        rest = rest - probe.divergence_of_stress(axis)
        yield f"momentum along {axis}", _largest(rest) * END / (mixture * speed)
        rest = coupling * rock_rate + fluid * fluid_rate + probe.derivative("p", axis)
        rest = rest + rock.drag * probe.value(f"v{index}_f")
        yield f"momentum of the fluid along {axis}", _largest(rest) * END / (
            mixture * speed
        )
    pressing = -rock.storage * (
        rock.alpha * probe.divergence() + probe.divergence(suffix="_f")
    )
    rest = probe.derivative("p", "t") - pressing
    yield "the pore pressure", _largest(rest) * END / stress
    for axes in ("xx", "yy", "zz", "xy", "yz", "xz"):
        rest = probe.derivative(f"s_{axes}", "t")
        rest = rest - 2.0 * rock.mu * probe.strain_rate(axes)
        if axes[0] == axes[1]:
            rest = rest - rock.lambda_ * probe.divergence() + rock.alpha * pressing
        yield f"Hooke's law of s_{axes}", _largest(rest) * END / stress


def self_test():
    """Hold the solutions against the equations they are meant to solve."""
    cases = Path(__file__).resolve().parent / "cases"
    media = {
        "elastic": medium_of(cases / "material-elastic.yaml"),
        "attenuating": medium_of(
            cases / "material-faultmodes-viscoelastic.yaml", (3.0, 100.0, 3)
        ),
        "porous": medium_of(cases / "material-poroelastic-permeable.yaml"),
    }
    failures = []

    def expect(what, value, limit):
        print(f"{what}: {value:.2g} (at most {limit:.2g})")
        if not value <= limit:
            failures.append(what)

    for name, medium, kind in (
        (f"{problem}, {kind}", medium, problem)
        for kind, medium in media.items()
        for problem in problems_of(medium)
    ):
        problem = PROBLEMS[kind](medium)
        probe = _Probe(problem.waves)
        laws = _porous_laws if isinstance(medium, PorousRock) else _solid_laws
        for law, rest in laws(medium, probe):
            expect(f"{name}: {law}", rest, 1e-6)

        # the period along x, and what is continuous across the fault: the traction and
        # the velocity along x, and the pore pressure and the flow of the fluid
        y, t = probe.y, probe.t
        across = ("s_xx", "s_xy", "s_xz", "v1", "p", "v1_f")
        for place, distance, quantities in (
            ("the ends of the box", 0.0, medium.quantities),
            ("the fault", X, [q for q in across if q in medium.quantities]),
        ):
            gap = max(
                _largest(
                    evaluate(problem.waves[q], distance, y, t, 1.0)
                    - evaluate(problem.waves[q], distance, y, t, -1.0)
                )
                / probe.size(QUANTITIES[6:] if q[0] == "v" else QUANTITIES[:6])
                for q in quantities
            )
            expect(f"{name}: jump at {place}", gap, 1e-12)

        # the friction law: the fault slips along y against its strength
        stress = probe.size(QUANTITIES[:6])
        pressure = problem.pressure - problem.on_fault("normal", y, t)
        path = problem.on_fault("slip-y", y, t) - problem.on_fault("slip-y", y, 0.0)
        friction = problem.static_friction - (
            problem.static_friction - problem.dynamic_friction
        ) * (path / problem.critical_slip)
        shear = evaluate(problem.initial_stress(), X, y, t, 1.0)
        shear = shear + problem.on_fault("s_xy", y, t)
        expect(
            f"{name}: shear stress against the strength",
            _largest(shear - friction * pressure) / stress,
            1e-12,
        )
        expect(
            f"{name}: shear stress across the slip",
            _largest(problem.on_fault("s_xz", y, t)) / stress,
            1e-12,
        )
        if not pressure.min() > 0.0:
            failures.append(f"{name}: the fault opens")
        if problem.static_friction > 0.0:
            rate = problem.on_fault("rate-y", y, t).min()
            print(f"{name}: slip rate of at least {rate:.2g} m/s")
            if not rate > 0.1:
                failures.append(f"{name}: the fault stops")
            if not path.max() < 0.5 * problem.critical_slip:
                failures.append(f"{name}: the slip comes close to d_c")

    for failure in failures:
        print(f"error: {failure}", file=sys.stderr)
    return 1 if failures else 0


def main(argv=None):
    parser = argparse.ArgumentParser(description="exact waves of a box with a fault")
    commands = parser.add_subparsers(dest="command", required=True)
    files = commands.add_parser("write", help="write the easi files of the cases")
    files.add_argument("directory")
    files.add_argument("material", help="the material file of the cases")
    files.add_argument(
        "--attenuation",
        nargs=3,
        type=float,
        metavar=("CENTRAL", "RATIO", "MECHANISMS"),
        help="FreqCentral, FreqRatio and the number of mechanisms of an anelastic build",
    )
    commands.add_parser("self-test", help="check the solutions")
    args = parser.parse_args(argv)
    if args.command == "write":
        write(args.directory, medium_of(args.material, args.attenuation))
        return 0
    return self_test()


if __name__ == "__main__":
    sys.exit(main())
