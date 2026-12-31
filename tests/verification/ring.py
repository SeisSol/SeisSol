# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""A free oscillation of a ring of two layers.

This is the exact solution of the cases on ring432: a closed shell of a
cylinder around the axis y, free inside and outside, of two media that meet
along a cylinder as well. The waves that its oscillation consists of cross this
curved face between the media all the time.

With the radius r and the angle a, from z towards x, the displacement has the
components

    U(r) cos(2 a),  V(r) sin(2 a)      along the radius and the angle,
    W(r) cos(2 a)                      along the axis,

each times a sine of the time, in both of these motions with a frequency of its
own. In a solid of the Lame parameters lambda and mu, U, V and W solve the
equation of motion, and in a fluid, the pressure P(r) cos(2 a) solves the wave
equation, and moves the fluid in the plane of the ring only. At the face,

    solid and solid:  the displacement and the traction are continuous,
    solid and fluid:  so is the displacement along the radius, and the traction
                      of the solid is the pressure of the fluid,
    fluid and fluid:  the pressure and the displacement along the radius,

and there is no traction at the free surfaces. That is an eigenvalue problem
for the square of the frequency for each of the two motions, which is solved by
collocation at Chebyshev points along the radius. Of the motion in the plane,
the lowest one mostly bends the ring, and the second one is taken, which
stretches the layers; of the one along the axis, the lowest one.

A damaged solid whose damage is zero and does not grow is one of these solids.

A case starts where the ring is unstrained, with nothing but a velocity. Easi
gets this velocity as polynomials: in each layer, U and V are written as
polynomials of r^2, times the powers of r that make polynomials of x and z of
the waves around the ring, and any polynomial of x and z is a sum of ones of
the distance along some directions in the plane.
"""

import math

import numpy as np

# the radii of the inner surface, of the face between the media and of the outer
# surface: those of ring432 in minimesh.py
RADII = (40.0, 60.0, 80.0)
# the waves around the ring, of both motions
AROUND = 2
# the polynomials of r^2 of the initial velocity have this many terms, for errors
# far below those of the scheme
TERMS = 12

_chebyshev = np.polynomial.chebyshev


class _Layer:
    """Functions of the radius in a layer, by their values at its Chebyshev
    points, of which the first one is the outer end and the last one the
    inner end."""

    def __init__(self, inner, outer, material, count):
        self.inner, self.outer = inner, outer
        self.density = material["rho"]
        self.lame, self.shear = material["lambda"], material["mu"]
        self.fluid = self.shear == 0.0
        points = np.cos(np.pi * np.arange(count) / (count - 1))
        self.r = 0.5 * (inner + outer) + 0.5 * (outer - inner) * points
        self._vandermonde = _chebyshev.chebvander(points, count - 1)
        slopes = _chebyshev.chebder(np.eye(count), axis=0)
        # takes the values of a polynomial to those of its derivative
        self.slope = (
            _chebyshev.chebvander(points, count - 2)
            @ slopes
            @ np.linalg.inv(self._vandermonde)
            * (2.0 / (outer - inner))
        )

    def at(self, values, r):
        """A function and its derivative at the radii r."""
        series = np.linalg.solve(self._vandermonde, values)
        scale = 2.0 / (self.outer - self.inner)
        s = (np.asarray(r) - 0.5 * (self.inner + self.outer)) * scale
        slope = _chebyshev.chebder(series) * scale
        return _chebyshev.chebval(s, series), _chebyshev.chebval(s, slope)


def _oscillation(operator, weight, index):
    """The frequency and the shape of the oscillation `index`, from the lowest
    one on: operator x = frequency^2 weight x."""
    # by the inverse of frequency^2, since `weight` has none
    values, vectors = np.linalg.eig(np.linalg.solve(operator, weight))
    chosen = np.argsort(-values.real)[index]
    return 1.0 / math.sqrt(values[chosen].real), vectors[:, chosen].real


class _Problem:
    """An eigenvalue problem of functions of the radius in the two layers, whose
    equations and conditions are rows of matrices."""

    def __init__(self, sizes):
        self._starts = np.cumsum([0, *sizes])
        total = self._starts[-1]
        self.operator, self.weight = np.zeros((total, total)), np.eye(total)

    def wide(self, side, block):
        """The rows of a layer as ones of both layers."""
        before, after = self._starts[side], self._starts[-1] - self._starts[side + 1]
        return np.pad(block, ((0, 0), (before, after)))

    def equations(self, side, block):
        """Sets the rows of a layer."""
        self.operator[self._starts[side] : self._starts[side + 1]] = block

    def condition(self, side, row, left, right=0.0):
        """left x = frequency^2 right x in place of an equation of a layer."""
        self.operator[self._starts[side] + row] = left
        self.weight[self._starts[side] + row] = right

    def solve(self, index):
        """The frequency with this index, and the shape of the oscillation in either
        layer."""
        frequency, shape = _oscillation(self.operator, self.weight, index)
        return frequency, np.split(shape, self._starts[1:-1])


class Ring:
    """The oscillation of a ring whose inner and outer layer have the materials
    `materials`, maps of rho, lambda and mu. Its largest velocity is about
    1 m/s in either of its two motions."""

    def __init__(self, materials, count=28):
        self.layers = [
            _Layer(RADII[side], RADII[side + 1], materials[side], count)
            for side in (0, 1)
        ]
        self._count = count
        self._move_in_plane()
        self._move_along_axis()

    def _move_in_plane(self):
        n, m = self._count, AROUND
        problem = _Problem([n if layer.fluid else 2 * n for layer in self.layers])
        rows = []
        for side, layer in enumerate(self.layers):
            slope, over = layer.slope, np.diag(1.0 / layer.r)
            if layer.fluid:
                pressure = np.eye(n)
                problem.equations(
                    side,
                    problem.wide(
                        side,
                        -(layer.lame / layer.density)
                        * (slope @ slope + over @ slope - m**2 * over @ over),
                    ),
                )
                rows.append(
                    {
                        "radial": problem.wide(side, -pressure),
                        # the displacement along the radius, times frequency^2
                        "moving": problem.wide(side, slope / layer.density),
                    }
                )
                continue
            u, v = np.eye(n, 2 * n), np.eye(n, 2 * n, n)
            along = over @ (u + m * v)
            compression = layer.lame * (slope @ u + along)
            radial = compression + 2.0 * layer.shear * slope @ u
            around = compression + 2.0 * layer.shear * along
            shearing = layer.shear * (slope @ v - over @ (v + m * u))
            force = np.vstack(
                (
                    slope @ radial + over @ (radial - around + m * shearing),
                    slope @ shearing + over @ (2.0 * shearing - m * around),
                )
            )
            problem.equations(side, problem.wide(side, -force / layer.density))
            rows.append(
                {
                    name: problem.wide(side, block)
                    for name, block in (
                        ("u", u),
                        ("v", v),
                        ("radial", radial),
                        ("shearing", shearing),
                    )
                }
            )

        # the tractions in units of a modulus, so that all rows are about as large
        unit = max(layer.lame for layer in self.layers)
        first, last = 0, n - 1
        for side, end in ((0, last), (1, first)):
            problem.condition(side, end, rows[side]["radial"][end] / unit)
            if not self.layers[side].fluid:
                problem.condition(side, n + end, rows[side]["shearing"][end] / unit)
        # the face: the outer end of the inner layer, and the inner end of the outer one
        faces = [
            {name: block[end] for name, block in rows[side].items()}
            for side, end in ((0, first), (1, last))
        ]
        problem.condition(0, first, (faces[0]["radial"] - faces[1]["radial"]) / unit)
        fluids = [side for side, layer in enumerate(self.layers) if layer.fluid]
        if not fluids:
            shearing = faces[0]["shearing"] - faces[1]["shearing"]
            problem.condition(0, n + first, shearing / unit)
            problem.condition(1, last, faces[0]["u"] - faces[1]["u"])
            problem.condition(1, n + last, faces[0]["v"] - faces[1]["v"])
        elif len(fluids) == 2:
            problem.condition(1, last, faces[0]["moving"] - faces[1]["moving"])
        else:
            (fluid,) = fluids
            solid = 1 - fluid
            end = first if solid == 0 else last
            problem.condition(solid, n + end, faces[solid]["shearing"] / unit)
            # the row left of the face, of the outer layer
            problem.condition(1, last, faces[fluid]["moving"], faces[solid]["u"])

        self.frequency, shapes = problem.solve(1)
        self._radial, self._around = [], []
        for layer, shape in zip(self.layers, shapes):
            if layer.fluid:
                inertia = layer.density * self.frequency**2
                self._radial.append(layer.slope @ shape / inertia)
                self._around.append(-m * shape / layer.r / inertia)
            else:
                self._radial.append(shape[:n])
                self._around.append(shape[n:])
        largest = max(np.abs(part).max() for part in self._radial + self._around)
        self._radial = [part / largest for part in self._radial]
        self._around = [part / largest for part in self._around]

    def _move_along_axis(self):
        n, m = self._count, AROUND
        self._axial = [np.zeros(n), np.zeros(n)]
        # of no motion, the frequency does not matter
        self.axial_frequency = 1.0
        solids = [side for side, layer in enumerate(self.layers) if not layer.fluid]
        if not solids:
            return
        problem = _Problem([n if side in solids else 0 for side in (0, 1)])
        first, last = 0, n - 1
        unit = max(self.layers[side].shear for side in solids)
        values, tractions = {}, {}
        for side in solids:
            layer = self.layers[side]
            slope, over = layer.slope, np.diag(1.0 / layer.r)
            operator = slope @ slope + over @ slope - m**2 * over @ over
            problem.equations(
                side, problem.wide(side, -(layer.shear / layer.density) * operator)
            )
            values[side] = problem.wide(side, np.eye(n))
            tractions[side] = problem.wide(side, layer.shear / unit * slope)
            for end in (first, last):
                problem.condition(side, end, tractions[side][end])
        if len(solids) == 2:
            problem.condition(0, first, values[0][first] - values[1][last])
            problem.condition(1, last, tractions[0][first] - tractions[1][last])
        self.axial_frequency, shapes = problem.solve(0)
        largest = max(np.abs(shape).max() for shape in shapes if shape.size)
        for side in solids:
            self._axial[side] = shapes[side] / largest

    def side_of(self, point):
        """The layer a point lies in: 0 for the inner one, 1 for the outer one."""
        return int(math.hypot(point[0], point[2]) > RADII[1])

    def fields(self, point, times, side=None):
        """The velocity (3, times) and the stress (3, 3, times) at a point over
        the times `times`, in the layer `side` for a point on the face."""
        x, _, z = point
        r, angle = math.hypot(x, z), math.atan2(x, z)
        if side is None:
            side = self.side_of(point)
        layer = self.layers[side]
        (u, du), (v, dv), (w, dw) = (
            layer.at(shapes[side], r)
            for shapes in (self._radial, self._around, self._axial)
        )
        cosine, sine = math.cos(AROUND * angle), math.sin(AROUND * angle)
        along = (u + AROUND * v) / r
        compression = layer.lame * (du + along)
        shearing = layer.shear * (dv - (v + AROUND * u) / r) * sine
        # along the radius, the angle and the axis
        plane_velocity = np.array([u * cosine, v * sine, 0.0])
        plane_strain = np.array(
            [
                [(compression + 2.0 * layer.shear * du) * cosine, shearing, 0.0],
                [shearing, (compression + 2.0 * layer.shear * along) * cosine, 0.0],
                [0.0, 0.0, compression * cosine],
            ]
        )
        axial_velocity = np.array([0.0, 0.0, w * cosine])
        axial_strain = np.zeros((3, 3))
        axial_strain[0, 2] = axial_strain[2, 0] = layer.shear * dw * cosine
        axial_strain[1, 2] = axial_strain[2, 1] = -layer.shear * AROUND * w / r * sine

        frame = np.array(
            [
                [math.sin(angle), 0.0, math.cos(angle)],
                [math.cos(angle), 0.0, -math.sin(angle)],
                [0.0, 1.0, 0.0],
            ]
        )
        times = np.asarray(times, dtype=float)
        velocity, stress = np.zeros((3, times.size)), np.zeros((3, 3, times.size))
        for frequency, moving, strained in (
            (self.frequency, plane_velocity, plane_strain),
            (self.axial_frequency, axial_velocity, axial_strain),
        ):
            velocity += np.multiply.outer(frame.T @ moving, np.cos(frequency * times))
            stress += np.multiply.outer(
                frame.T @ strained @ frame, np.sin(frequency * times) / frequency
            )
        return velocity, stress

    def strain(self, point, stress):
        """The strain (3, 3, times) of the solid at a point under the stress there."""
        layer = self.layers[self.side_of(point)]
        share = layer.lame / (3.0 * layer.lame + 2.0 * layer.shear)
        mean = np.multiply.outer(np.eye(3), share * np.trace(stress))
        return (stress - mean) / (2.0 * layer.shear)

    def polynomials(self, side):
        """The initial velocity in a layer as a sum over directions in the plane
        of the ring: the directions as vectors (directions, x and z) over the
        outer radius of the layer, and for each, the coefficients of the
        polynomials of the distance along it (directions, x and y and z, powers)
        from the constant on."""
        layer, m = self.layers[side], AROUND
        together = 0.5 * (self._radial[side] + self._around[side])
        apart = 0.5 * (self._radial[side] - self._around[side])
        # a component, whether it goes with the sine of a number of waves around
        # the ring, this number, and the function of the radius
        parts = (
            (0, True, m + 1, together),
            (0, True, m - 1, -apart),
            (1, False, m, self._axial[side]),
            (2, False, m + 1, together),
            (2, False, m - 1, apart),
        )
        powers = m + 2 * TERMS
        # one more than the highest power, which makes the sums below exact
        angles = np.pi * np.arange(powers) / powers
        coefficients = np.zeros((powers, 3, powers))
        # r^2 at Chebyshev points, in units of the outer radius
        low = (layer.inner / layer.outer) ** 2
        points = np.cos(np.pi * (np.arange(TERMS) + 0.5) / TERMS)
        squares = 0.5 * (low + 1.0) + 0.5 * (1.0 - low) * points
        for component, odd, waves, shape in parts:
            values, _ = layer.at(shape, layer.outer * np.sqrt(squares))
            series = np.polynomial.Polynomial.fit(
                squares, values / squares ** (0.5 * waves), TERMS - 1
            )
            shares = np.sin(waves * angles) if odd else np.cos(waves * angles)
            for term, factor in enumerate(series.convert().coef):
                # r^power cos(waves a), or the sine, from the powers of
                # r cos(a - angle), which hold it with the share binomial / 2^(power - 1)
                power = waves + 2 * term
                share = factor * 2.0**power / (powers * math.comb(power, term))
                coefficients[:, component, power] += share * shares
        directions = np.column_stack((np.sin(angles), np.cos(angles))) / layer.outer
        return directions, coefficients

    def initial_state(self):
        """The initial state as an easi file, for a mesh whose inner layer is the
        group 1 and whose outer one is the group 2."""

        def numbers(values):
            return "[" + ", ".join(repr(float(value)) for value in values) + "]"

        layers = [self.polynomials(side) for side in (0, 1)]
        # both layers take the same number of directions, so that one map adds up either's
        names = [
            [f"{axis}{index:02d}" for axis in "xyz"]
            for index in range(len(layers[0][0]))
        ]
        # easi sorts the inputs of a map by their names
        inputs = sorted(name for group in names for name in group)
        # (the layer is chosen inside of the !EvalModel, not around it: up to easi 1.5.1, an
        # !EvalModel that gets some of the points only writes behind the end of its values)
        lines = [
            "# The initial state of a ring, written by ring.py",
            "!Switch",
            "[v1, v2, v3]: !EvalModel",
            f"  parameters: [{', '.join(inputs)}]",
            "  model: !Any",
            "    components:",
        ]
        for side, (directions, coefficients) in enumerate(layers):
            lines += [
                "    - !GroupFilter",
                f"      groups: {side + 1}",
                "      components: !Switch",
            ]
            for group, (x, z), polynomials in zip(names, directions, coefficients):
                lines += [
                    f"        [{', '.join(group)}]: !AffineMap",
                    "          matrix:",
                    f"            s: {numbers((x, 0.0, z))}",
                    "          translation:",
                    "            s: 0.0",
                    "          components: !PolynomialMap",
                    "            map:",
                ]
                lines += [
                    f"              {name}: {numbers(polynomial[::-1])}"
                    for name, polynomial in zip(group, polynomials)
                ]
        lines += ["  components: !AffineMap", "    matrix:"]
        lines += [
            f"      v{component}: {numbers(name[0] == axis for name in inputs)}"
            for component, axis in enumerate("xyz", 1)
        ]
        lines.append("    translation:")
        lines += [f"      v{component}: 0.0" for component in (1, 2, 3)]
        components = ("xx", "yy", "zz", "xy", "yz", "xz")
        rest = [f"{tensor}_{name}" for tensor in ("s", "eps") for name in components]
        rest += ["pprime", "alpha", "breakage"]
        lines += [f"[{', '.join(rest)}]: !ConstantMap", "  map:"]
        lines += [f"    {name}: 0.0" for name in rest]
        return "\n".join(lines) + "\n"


def read_ring(path):
    """The ring of the media of an easi file, whose group 1 is the inner layer and
    whose group 2 is the outer one."""
    import fault1d

    maps = fault1d.read_constant_maps(path)
    if set(maps) != {1, 2}:
        raise SystemExit(f"{path} does not give the media of the groups 1 and 2")
    return Ring([maps[1], maps[2]])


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

    hard = {"rho": 2700.0, "lambda": 3.24e10, "mu": 3.24e10}
    soft = {"rho": 2300.0, "lambda": 1.2e10, "mu": 0.9e10}
    water = {"rho": 1000.0, "lambda": 2.25e9, "mu": 0.0}
    oil = {"rho": 850.0, "lambda": 1.3e9, "mu": 0.0}
    angles = (0.1, 1.0, 2.5, -2.2)

    def position(r, angle, y=3.0):
        return np.array([r * math.sin(angle), y, r * math.cos(angle)])

    for name, materials in (
        ("solid and solid", (hard, soft)),
        ("solid and fluid", (hard, water)),
        ("fluid and solid", (water, hard)),
        ("fluid and fluid", (water, oil)),
    ):
        ring = Ring(materials)
        time, instant, space = 0.004, 1e-7, 1e-3
        kinds = ("force", "rate", "strain", "velocity", "traction")
        sizes = dict.fromkeys(kinds, 0.0)
        errors = dict(sizes) | {"surface": 0.0}

        def note(kind, error, size=None):
            errors[kind] = max(errors[kind], np.abs(error).max())
            if size is not None:
                sizes[kind] = max(sizes[kind], np.abs(size).max())

        # the equation of motion and Hooke's law, by differences
        for r, angle in zip((43.0, 57.0, 63.0, 78.0), angles):
            point = position(r, angle)
            layer = ring.layers[ring.side_of(point)]
            velocities, stresses = ring.fields(point, (time - instant, time + instant))
            gradient, force = np.zeros((3, 3)), np.zeros(3)
            for axis, step in enumerate(space * np.eye(3)):
                before = ring.fields(point - step, [time])
                after = ring.fields(point + step, [time])
                gradient[:, axis] = (after[0] - before[0])[:, 0] / (2.0 * space)
                force += (after[1] - before[1])[:, axis, 0] / (2.0 * space)
            rate = layer.lame * np.trace(gradient) * np.eye(3)
            rate += layer.shear * (gradient + gradient.T)
            if not layer.fluid:
                strain = ring.strain(point, stresses) @ (-0.5, 0.5) / instant
                note("strain", strain - 0.5 * (gradient + gradient.T), strain)
            inertia = layer.density * (velocities @ (-0.5, 0.5)) / instant
            note("force", inertia - force, force)
            note("rate", stresses @ (-0.5, 0.5) / instant - rate, rate)
            # the polynomials of the initial velocity
            directions, coefficients = ring.polynomials(ring.side_of(point))
            along = directions @ point[[0, 2]]
            powers = along[:, None] ** np.arange(coefficients.shape[2])
            velocity = np.einsum("dcp,dp->c", coefficients, powers)
            exact = ring.fields(point, [0.0])[0][:, 0]
            note("velocity", velocity - exact, exact)

        # the conditions at the face and at the free surfaces
        jump = 0.0
        for angle in angles:
            normal = position(1.0, angle, 0.0)
            (v0, s0), (v1, s1) = (
                ring.fields(position(RADII[1], angle), [time], side) for side in (0, 1)
            )
            note("traction", (s0 - s1)[..., 0] @ normal, s0[..., 0] @ normal)
            slip = (v0 - v1)[:, 0]
            if any(layer.fluid for layer in ring.layers):
                slip = normal @ slip
            jump = max(jump, np.abs(slip).max())
            for side, r in ((0, RADII[0]), (1, RADII[2])):
                stress = ring.fields(position(r, angle), [time], side)[1][..., 0]
                note("surface", stress @ normal)

        check(f"{name}: the equation of motion", errors["force"] / sizes["force"], 1e-6)
        check(f"{name}: Hooke's law", errors["rate"] / sizes["rate"], 1e-6)
        if sizes["strain"] > 0.0:
            check(f"{name}: the strains", errors["strain"] / sizes["strain"], 1e-6)
        check(f"{name}: the velocities at the face", jump, 1e-7)
        for kind, what in (("traction", "the face"), ("surface", "the surfaces")):
            error = errors[kind] / sizes["traction"]
            check(f"{name}: the tractions at {what}", error, 1e-6)
        error = errors["velocity"] / sizes["velocity"]
        check(f"{name}: the polynomials", error, 1e-6)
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
