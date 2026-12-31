#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Write the point sources of the verification cases of the copies of the cells.

``source-s<N>.fsrm`` holds one source for every simulation of a run of N
simulations, each with a position, an orientation, a size, an onset and a
moment rate of its own, so that no two simulations carry the same wave.
``source-copies-s<N>.fsrm`` holds the same sources twice over: a run of 2N
simulations deals them out to its simulations in turn, so that its simulations
s and N + s carry the wave of the simulation s of the run of N simulations.

The sources push as well as they turn, so that the density of the material
around them scales them. Every position lies inside a cell of the mesh box48,
away from its faces.

    python3 sources.py cases 1 8 32
"""

import argparse
import math
import random
from pathlib import Path

# the step width of the cases, which the moment rates are sampled with
TIMESTEP = 6.103515625e-05
SAMPLES = 16

# box48: the cube [-50, 50]^3, cut into eight cubes and each of them into six
# tetrahedra along its diagonal, whose faces lie where two coordinates are
# equal relative to the cube
EDGE = 50.0
MARGIN = 0.05


def inside(point):
    """Whether a point lies inside a cell of box48, at least MARGIN cube edges from its faces."""
    local = [(value + 2 * EDGE) % EDGE / EDGE for value in point]
    if any(value < MARGIN or value > 1 - MARGIN for value in local):
        return False
    return all(
        abs(local[i] - local[j]) >= MARGIN for i in range(3) for j in range(i + 1, 3)
    )


def source(generator, index):
    """The parameters and the sampled moment rate of a source."""
    while True:
        point = [round(generator.uniform(-48.0, 48.0), 3) for _ in range(3)]
        if inside(point):
            break
    strike = round(generator.uniform(0.0, 360.0), 1)
    dip = round(generator.uniform(10.0, 90.0), 1)
    rake = round(generator.uniform(-180.0, 180.0), 1)
    area = round(generator.uniform(0.5, 2.0), 3)
    onset = round(generator.uniform(0.0, 4.0) * TIMESTEP, 9)
    centre = 4.0 + index % 3
    width = 1.0 + 0.25 * (index % 4)
    rate = [
        1.0e9 * math.exp(-(((sample - centre) / width) ** 2))
        for sample in range(SAMPLES)
    ]
    return point + [strike, dip, rake, area, onset], rate


def write(
    path,
    sources,
    tensor=((0.0, 1.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 0.0)),
    velocity=(0.0, 0.0, 1.0),
):
    """Writes point sources as an FSRM file, with one moment tensor and one velocity for
    all of them; `sources` holds the parameters and the samples of the rate of each."""
    lines = ["moment tensor"]
    lines += [" ".join(map(repr, row)) for row in tensor]
    lines += [
        "solid velocity component",
        " ".join(map(repr, velocity)),
        "number of point sources",
        str(len(sources)),
        "point source parameters",
    ]
    lines += [
        " ".join(repr(value) for value in parameters) for parameters, _ in sources
    ]
    lines += ["source function: dt, number of samples", f"{TIMESTEP!r} {SAMPLES}"]
    lines += ["samples"]
    lines += [" ".join(f"{value:.9e}" for value in rate) for _, rate in sources]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


# the first Lame parameter of the material of box48 (cases/material-elastic.yaml) and its shear
# modulus, and the latter as the subfaults state it that bring their own
LAMBDA = 3.24e10
MU = 3.24e10
OWN_MU = 2.0e10


class Subfault:
    """A patch of a finite source: where it lies, how it is oriented and how fast it slips along
    its two tangents and opens along its normal."""

    def __init__(self, generator, index, opening):
        parameters, _ = source(generator, index)
        self.point = parameters[:3]
        self.strike, self.dip, self.rake, self.area, self.onset = parameters[3:]
        # zero takes the shear modulus of the material
        self.mu = OWN_MU if opening or index % 2 == 0 else 0.0
        # of other lengths in each direction; the second one has none at some subfaults
        slip = [SAMPLES, 0 if index % 3 == 2 else SAMPLES - 5, 0]
        self.rates = [
            self._rate(generator, count)
            for count in ([0, 0, SAMPLES] if opening else slip)
        ]

    @staticmethod
    def _rate(generator, count):
        """`count` samples of a slip rate that starts and ends at rest."""
        peak = generator.uniform(-1.0, 1.0)
        return [
            float(f"{peak * math.sin(math.pi * k / (count - 1)) ** 2:.9e}")
            for k in range(count)
        ]

    def basis(self):
        """The tangents and the normal, as the FSRM reader turns a moment tensor by the angles
        (transformMomentTensor)."""
        strike, dip, rake = map(math.radians, (self.strike, self.dip, self.rake))
        along = (math.sin(strike), math.cos(strike), 0.0)
        across = (math.cos(strike), -math.sin(strike), 0.0)
        down = [math.cos(dip) * value for value in along]
        down[2] = -math.sin(dip)
        tan1 = [math.cos(rake) * a + math.sin(rake) * b for a, b in zip(across, down)]
        tan2 = [math.cos(rake) * b - math.sin(rake) * a for a, b in zip(across, down)]
        normal = [math.sin(dip) * value for value in along]
        normal[2] = math.cos(dip)
        return tan1, tan2, normal


def write_finite(directory, count, opening):
    """Write a finite source with two subfaults for each of `count` simulations as an NRF file,
    and as the point sources of an FSRM file that are the same.

    A slip s of a subfault with the normal n and the area A is the moment tensor -A C (s x n) in
    the terms of an FSRM file, whose moment tensor all of its sources share, turned by their
    angles: along the first tangent that is a double couple at the rake of the subfault, along the
    second one at a rake 90 degrees further.
    """
    generator = random.Random(1000 * count + opening)
    subfaults = [Subfault(generator, index, opening) for index in range(2 * count)]
    name = f"source-{'opening' if opening else 'slip'}-s{count}"

    points, rates = [], []
    if opening:
        moment = [LAMBDA, LAMBDA, LAMBDA + 2 * OWN_MU]
        tensor = [[-moment[i] if i == j else 0.0 for i in range(3)] for j in range(3)]
        directions = [(2, 0.0)]
    else:
        tensor = [[0.0, 0.0, -1.0], [0.0, 0.0, 0.0], [-1.0, 0.0, 0.0]]
        directions = [(0, 0.0), (1, 90.0)]
    for direction, turn in directions:
        for subfault in subfaults:
            size = subfault.area * (1.0 if opening else subfault.mu or MU)
            # (an FSRM file has its angles in radians)
            angles = [subfault.strike, subfault.dip, subfault.rake + turn]
            angles = [math.radians(angle) for angle in angles]
            points.append(subfault.point + angles + [size, subfault.onset])
            rate = subfault.rates[direction]
            rates.append(rate + [0.0] * (SAMPLES - len(rate)))
    write(directory / f"{name}.fsrm", list(zip(points, rates)), tensor, [0.0] * 3)
    write_nrf(directory / f"{name}.nrf", subfaults)


def write_nrf(path, subfaults):
    """Write subfaults as rconv does: a netCDF file, which is one of HDF5 whose dimensions are
    dimension scales, and whose compound types are named and follow those they are made of.
    """
    import h5py
    import numpy as np

    vector = np.dtype([(axis, "<f8") for axis in "xyz"])
    scalars = [(name, "<f8") for name in ("tinit", "timestep", "mu", "area")]
    vectors = [(name, vector) for name in ("tan1", "tan2", "normal")]
    offsets = np.zeros((len(subfaults) + 1, 3), dtype="<u4")
    for index, subfault in enumerate(subfaults):
        offsets[index + 1] = offsets[index] + [len(rate) for rate in subfault.rates]

    with h5py.File(path, "w", track_order=True) as handle:
        handle["Vector3"] = vector
        handle["Subfault"] = np.dtype(scalars + vectors)
        sizes = [len(subfaults), len(subfaults) + 1, 3, *offsets[-1]]
        names = ["source", "sroffset", "direction", "sample1", "sample2", "sample3"]
        for name, size in zip(names, sizes):
            handle.create_dataset(name, (size,), dtype=">f4").make_scale(name)

        def variable(name, dimensions, values, dtype):
            dataset = handle.create_dataset(name, data=values, dtype=dtype)
            for axis, dimension in enumerate(dimensions):
                dataset.dims[axis].attach_scale(handle[dimension])

        centres = [tuple(subfault.point) for subfault in subfaults]
        patches = [
            (subfault.onset, TIMESTEP, subfault.mu, subfault.area)
            + tuple(tuple(axis) for axis in subfault.basis())
            for subfault in subfaults
        ]
        for name, values, kind in (
            ("centres", centres, "Vector3"),
            ("subfaults", patches, "Subfault"),
        ):
            values = np.array(values, dtype=handle[kind].dtype)
            variable(name, ["source"], values, handle[kind])
        variable("sroffsets", ["sroffset", "direction"], offsets, "<u4")
        for direction in range(3):
            rate = [
                value for subfault in subfaults for value in subfault.rates[direction]
            ]
            variable(
                f"sliprates{direction + 1}", [f"sample{direction + 1}"], rate, "<f8"
            )


def main():
    """Writes the source files for the given numbers of fused simulations, with
    `--finite` those of finite sources."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("directory", type=Path)
    parser.add_argument("simulations", type=int, nargs="+")
    parser.add_argument(
        "--finite",
        action="store_true",
        help="write finite sources, each as an NRF and as an FSRM file, instead",
    )
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    for count in args.simulations:
        if args.finite:
            write_finite(args.directory, count, opening=False)
            write_finite(args.directory, count, opening=True)
            continue
        # the sources of a count do not depend on the other counts written
        generator = random.Random(count)
        sources = [source(generator, index) for index in range(count)]
        write(args.directory / f"source-s{count}.fsrm", sources)
        write(args.directory / f"source-copies-s{count}.fsrm", sources + sources)


if __name__ == "__main__":
    main()
