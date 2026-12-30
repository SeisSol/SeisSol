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
2 X = 1200 m long both across the fault x = 0 and along y. Nothing depends on z, and
the solid is the one of cases/material-elastic.yaml. With r = X - |x|, a displacement
along the fault that is odd in x and proportional to sin(q r) or sinh(q r) vanishes at
r = 0, where the period puts the two ends of the box together; at the fault, it leaves
a slip. Such displacements are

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

    python3 faultmodes.py write DIRECTORY    the easi files of the cases
    python3 faultmodes.py self-test
"""

import argparse
import math
import sys
from pathlib import Path
from typing import NamedTuple

# the material of cases/material-elastic.yaml, group 1
RHO, MU, LAMBDA = 2700.0, 3.24e10, 3.24e10
CS, CP = math.sqrt(MU / RHO), math.sqrt((LAMBDA + 2.0 * MU) / RHO)

# half the length of the box across the fault, and its length along y
X, LENGTH = 600.0, 1200.0
K = 2.0 * math.pi / LENGTH

# the end of the runs, 500 steps of 2^-12 s: none of the waves has its slip rate or its stresses
# pass through zero there
END = 0.1220703125

QUANTITIES = ("s_xx", "s_yy", "s_zz", "s_xy", "s_yz", "s_xz", "v1", "v2", "v3")

# the derivative of f(k t) is sign k g(k t), by f: (g, sign)
DERIVATIVES = {
    "sin": ("cos", 1.0),
    "cos": ("sin", -1.0),
    "sinh": ("cosh", 1.0),
    "cosh": ("sinh", 1.0),
    "exp": ("exp", 1.0),
}
CONSTANT = ("cos", 0.0)


class Term(NamedTuple):
    """The product of a factor, the sign of x if it is odd in x, and of a function of
    r = X - |x|, one of y and one of the time, each given by its name and by the number
    that multiplies its argument."""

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
        name, number = getattr(term, argument)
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
    return _derived(terms, "time")


def evaluate(terms, r, y, t, side):
    """The sum of the terms, at points whose x has the sign `side`; numbers or arrays."""
    import numpy as np

    total = np.zeros(np.broadcast(r, y, t, side).shape)
    for term in terms:
        value = term.factor * (side if term.odd else 1.0)
        for (name, number), argument in zip(term[2:], (r, y, t)):
            value = value * getattr(np, name)(number * np.asarray(argument))
        total = total + value
    return total


def fields(displacement):
    """The terms of the stresses and of the velocities of a displacement along x, y and
    z that does not depend on z."""
    u_x, u_y, u_z = displacement
    e_xx, e_yy = d_dx(u_x), d_dy(u_y)
    dilatation = scaled(LAMBDA, e_xx + e_yy)
    result = {
        "s_xx": dilatation + scaled(2.0 * MU, e_xx),
        "s_yy": dilatation + scaled(2.0 * MU, e_yy),
        "s_zz": dilatation,
        "s_xy": scaled(MU, d_dy(u_x) + d_dx(u_y)),
        "s_yz": scaled(MU, d_dy(u_z)),
        "s_xz": scaled(MU, d_dx(u_z)),
        "v1": d_dt(u_x),
        "v2": d_dt(u_y),
        "v3": d_dt(u_z),
    }
    return {quantity: combined(terms) for quantity, terms in result.items()}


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


def antiplane(slip, growth):
    """The antiplane mode of this slip at y = 0 at the start."""
    shape = Term(
        1.0,
        True,
        _harmonic(K**2 + growth / CS**2, False),
        ("cos", K),
        _in_time(growth),
    )
    return [], [], scaled(slip / _at_start(jump([shape])), [shape])


def in_plane(slip, growth):
    """The in-plane mode of this slip at y = 0 at the start, without a normal stress on
    the fault, and the shear stress it leaves there at y = 0 at the start."""

    def potentials(pressure, shear):
        # rot along the plane: (d/dy, -d/dx) of the potential along z
        phi = [
            Term(
                pressure,
                True,
                _harmonic(K**2 + growth / CP**2, False),
                ("sin", K),
                _in_time(growth),
            )
        ]
        psi = [
            Term(
                shear,
                False,
                _harmonic(K**2 + growth / CS**2, True),
                ("cos", K),
                _in_time(growth),
            )
        ]
        return d_dx(phi) + d_dy(psi), d_dy(phi) + scaled(-1.0, d_dx(psi)), []

    # the normal stress goes with sin(k y)
    normal = [
        _at_start(fields(potentials(*unit))["s_xx"], 0.25 * LENGTH)
        for unit in ((1.0, 0.0), (0.0, 1.0))
    ]
    ratio = -normal[0] / normal[1]
    amplitude = slip / _at_start(jump(potentials(1.0, ratio)[1]))
    mode = potentials(amplitude, amplitude * ratio)
    return mode, _at_start(fields(mode)["s_xy"])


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


def in_plane_growth(weakening):
    """h'' / h of the in-plane mode with the lowest frequency of a fault whose strength
    falls by `weakening` per slip."""
    # in units of (c_s k)^2, away from the poles; a fault without strength has -0.77
    low, high = -0.9, -0.5
    return (CS * K) ** 2 * _root(
        lambda growth: in_plane(1.0, growth * (CS * K) ** 2)[1] + weakening, low, high
    )


def together(*displacements):
    """The sum of displacements."""
    return tuple(
        [term for terms in part for term in terms] for part in zip(*displacements)
    )


class Problem(NamedTuple):
    """The displacement of a problem, and the friction of its fault."""

    displacement: tuple
    # the normal stress on the fault before the waves, in compression
    pressure: float
    static_friction: float
    dynamic_friction: float
    critical_slip: float

    def weakening(self):
        """By how much the strength falls per slip."""
        drop = self.pressure * (self.static_friction - self.dynamic_friction)
        return drop / self.critical_slip

    def on_fault(self, quantity, y, t):
        """The slip or its rate, along y or z ("slip-y", "rate-z"), or a stress of the
        waves on the fault."""
        kind, _, axis = quantity.partition("-")
        if kind in ("slip", "rate"):
            terms = jump(self.displacement["xyz".index(axis)])
            if kind == "rate":
                terms = d_dt(terms)
        else:
            terms = fields(self.displacement)[quantity]
        return evaluate(terms, X, y, t, 1.0)

    def initial_stress(self):
        """The terms of the shear stress along y on the fault before the waves."""
        strength = self.static_friction * self.pressure
        slip = fixed(jump(self.displacement[1]), "time", 0.0)
        return combined(
            [Term(strength, False, CONSTANT, CONSTANT, CONSTANT)]
            + scaled(self.weakening(), slip)
        )


def free():
    waves = together(
        # the lowest frequency: no shear stress at the fault, as cos(q X) = 0
        antiplane(0.1, -(CS**2) * ((0.5 * math.pi / X) ** 2 + K**2)),
        in_plane(0.1, in_plane_growth(0.0))[0],
    )
    return Problem(waves, 1.0e6, 0.0, 0.0, 1.0)


def slide():
    friction = 0.6
    across = math.pi / X
    frequency = CP * math.hypot(across, K)

    def p_wave(amplitude, odd):
        potential = [
            Term(
                amplitude,
                odd,
                ("sin" if odd else "cos", across),
                ("sin" if odd else "cos", K),
                ("cos", frequency),
            )
        ]
        return d_dx(potential), d_dy(potential), []

    # the largest displacement of the P wave is 2 cm
    pressing = p_wave(0.02 / math.hypot(across, K), False)
    following = p_wave(1.0, True)
    size = -friction * _at_start(fields(pressing)["s_xx"])
    size /= _at_start(fields(following)["s_xy"])
    # a box that oscillates along y with cos(q X) = 0; the slip rate is the same at the
    # start and at the end, and larger in between
    rate = 0.5 * math.pi / X
    phase = 0.5 * (math.pi - CS * rate * END)
    sway = [
        Term(factor, True, ("sin", rate), CONSTANT, (name, CS * rate))
        for name, factor in (("cos", -math.cos(phase)), ("sin", math.sin(phase)))
    ]
    waves = together(
        pressing,
        [scaled(size, terms) for terms in following],
        ([], scaled(0.05, sway), []),
        in_plane(0.02, in_plane_growth(0.0))[0],
    )
    return Problem(waves, 5.0e7, friction, friction, 1.0)


def weakening():
    # the mode that does not depend on y grows by a factor of e in a fifth of a second
    growth = 5.0
    decay = growth / CS
    falls = 0.5 * MU * decay / math.tanh(decay * X)
    shape = [Term(1.0, True, ("sinh", decay), CONSTANT, ("exp", growth))]
    waves = together(
        ([], scaled(0.1 / _at_start(jump(shape)), shape), []),
        in_plane(0.02, in_plane_growth(falls))[0],
    )
    static, dynamic, critical_slip = 0.6, 0.5, 1.0
    pressure = falls * critical_slip / (static - dynamic)
    return Problem(waves, pressure, static, dynamic, critical_slip)


PROBLEMS = {"free": free, "slide": slide, "weakening": weakening}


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


def write(directory):
    """Write the state at the start and the fault of every problem, as
    faultmodes-<problem>-{initial,fault}.yaml."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    for name, problem in PROBLEMS.items():
        problem = problem()
        constant = {
            f"{kind}_{axes}": 0.0
            for kind in ("s", "nuc")
            for axes in ("xx", "yy", "zz", "xy", "yz", "xz")
        }
        del constant["s_xy"]
        constant["s_xx"] = -problem.pressure
        constant["mu_s"] = problem.static_friction
        constant["mu_d"] = problem.dynamic_friction
        constant["d_c"] = problem.critical_slip
        constant["cohesion"] = 0.0
        stress = _lua({"s_xy": problem.initial_stress()})
        files = {
            "initial": _lua(fields(problem.displacement)),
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
    squares over the points, relative to the waves."""
    import numpy as np

    r, side = X - np.abs(points[:, 0]), np.where(points[:, 0] < 0.0, -1.0, 1.0)
    waves = {
        quantity: evaluate(terms, r, points[:, 1], time, side)
        for quantity, terms in fields(problem.displacement).items()
    }
    errors = {}
    for name, kind in (("velocity", "v"), ("stress", "s")):
        exact = {q: values for q, values in waves.items() if q[0] == kind}
        rest = _norm(attributes[q] - values for q, values in exact.items())
        errors[name] = rest / _norm(exact.values())
    return errors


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


def self_test():
    """Hold the solutions against the equations they are meant to solve."""
    import numpy as np

    generator = np.random.default_rng(1)
    count = 400
    r = generator.uniform(1.0, X - 1.0, count)
    y = generator.uniform(-0.5 * LENGTH, 0.5 * LENGTH, count)
    t = generator.uniform(0.0, END, count)
    side = generator.choice([-1.0, 1.0], count)
    failures = []

    def expect(what, value, limit):
        print(f"{what}: {value:.2g} (at most {limit:.2g})")
        if not value <= limit:
            failures.append(what)

    for name, problem in PROBLEMS.items():
        problem = problem()
        state = fields(problem.displacement)
        sizes = {
            kind: max(
                _largest(evaluate(state[q], r, y, t, side))
                for q in QUANTITIES
                if q[0] == kind
            )
            for kind in "sv"
        }

        def derivative(quantity, axis, step):
            """By central differences of the fourth order, independent of the terms."""
            total = 0.0
            for shift, weight in ((1, 8.0), (-1, -8.0), (2, -1.0), (-2, 1.0)):
                delta = shift * step
                point = [r, y, t]
                # x = side (X - r)
                point["xyt".index(axis)] = point["xyt".index(axis)] + (
                    -side * delta if axis == "x" else delta
                )
                total = total + weight * evaluate(state[quantity], *point, side)
            return total / (12.0 * step)

        space, time = 0.5, 1.0e-4
        # rho dv/dt = div s, and Hooke's law of the rates; nothing depends on z
        frequency = 1.0 / END
        for velocity, (first, second) in {
            "v1": ("s_xx", "s_xy"),
            "v2": ("s_xy", "s_yy"),
            "v3": ("s_xz", "s_yz"),
        }.items():
            rest = RHO * derivative(velocity, "t", time) - (
                derivative(first, "x", space) + derivative(second, "y", space)
            )
            expect(
                f"{name}: momentum along {velocity}",
                _largest(rest) / (RHO * sizes["v"] * frequency),
                1e-6,
            )
        v = {
            (i, axis): derivative(f"v{i}", axis, space)
            for i in (1, 2, 3)
            for axis in "xy"
        }
        dilatation = LAMBDA * (v[1, "x"] + v[2, "y"])
        rates = {
            "s_xx": dilatation + 2.0 * MU * v[1, "x"],
            "s_yy": dilatation + 2.0 * MU * v[2, "y"],
            "s_zz": dilatation,
            "s_xy": MU * (v[1, "y"] + v[2, "x"]),
            "s_yz": MU * v[3, "y"],
            "s_xz": MU * v[3, "x"],
        }
        for quantity, rate in rates.items():
            rest = derivative(quantity, "t", time) - rate
            expect(
                f"{name}: Hooke's law of {quantity}",
                _largest(rest) / (sizes["s"] * frequency),
                1e-6,
            )

        # the period along x, and what is continuous across the fault: the traction and
        # the velocity along x
        for place, distance, quantities in (
            ("the ends of the box", 0.0, QUANTITIES),
            ("the fault", X, ("s_xx", "s_xy", "s_xz", "v1")),
        ):
            gap = max(
                _largest(
                    evaluate(state[q], distance, y, t, 1.0)
                    - evaluate(state[q], distance, y, t, -1.0)
                )
                / sizes[q[0]]
                for q in quantities
            )
            expect(f"{name}: jump at {place}", gap, 1e-12)

        # the friction law: the fault slips along y against its strength
        pressure = problem.pressure - problem.on_fault("s_xx", y, t)
        path = problem.on_fault("slip-y", y, t) - problem.on_fault("slip-y", y, 0.0)
        friction = problem.static_friction - (
            problem.static_friction - problem.dynamic_friction
        ) * (path / problem.critical_slip)
        shear = evaluate(problem.initial_stress(), X, y, t, 1.0)
        shear = shear + problem.on_fault("s_xy", y, t)
        expect(
            f"{name}: shear stress against the strength",
            _largest(shear - friction * pressure) / sizes["s"],
            1e-12,
        )
        expect(
            f"{name}: shear stress across the slip",
            _largest(problem.on_fault("s_xz", y, t)) / sizes["s"],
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
    commands.add_parser("self-test", help="check the solutions")
    args = parser.parse_args(argv)
    if args.command == "write":
        write(args.directory)
        return 0
    return self_test()


if __name__ == "__main__":
    sys.exit(main())
