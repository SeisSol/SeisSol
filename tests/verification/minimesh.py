#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Generate and validate the tiny PUML meshes used by the verification pipeline.

The meshes here have between 6 and roughly 200 cells. They are not meant to
resolve anything; they exist so that every code path (material, boundary
condition, friction law, plasticity) can be exercised in seconds, and so that a
drift in the numerics is visible in a handful of numbers.

The meshes are generated rather than checked in: the specification is text, the
HDF5 file is a build artifact. A generated mesh can be parameterised (skew,
fault plane, periodicity, cell ordering), which a checked-in binary cannot.

Cell ordering matters: PUML's ``none`` partitioner keeps the contiguous
distribution implied by the file order, so the order chosen here fully
determines the MPI decomposition. That is what makes an MPI-versus-serial
comparison reproducible; a graph partitioner would decide differently for every
rank count and library version.
"""

import argparse
import collections
import hashlib
import json
import math
import sys
import tempfile
from dataclasses import asdict, dataclass, replace
from itertools import permutations
from pathlib import Path

import numpy as np

# --------------------------------------------------------------------------
# PUML conventions
#
# The tables below mirror what SeisSol's reader expects; they are not free
# choices. A face slot in /boundary is a *PUML* face index, i.e. it is defined
# by the local vertex triple listed here. SeisSol maps that to its own side
# numbering internally.
# --------------------------------------------------------------------------

FACE_VERTICES = ((1, 0, 2), (0, 1, 3), (1, 2, 3), (2, 0, 3))

FACE_TYPES = {
    "regular": 0,
    "free-surface": 1,
    "free-surface-gravity": 2,
    "dynamic-rupture": 3,
    "dirichlet": 4,
    "outflow": 5,
    "analytical": 7,
}

# a face carrying one of these has to have a neighbour; every other tag must
# not have one. SeisSol warns (and then aborts) if that is violated.
INTERNAL_FACE_TYPES = frozenset({0, 3})

# name -> (dtype, bits per face; None for one entry per face)
BOUNDARY_FORMATS = {
    "i32": (np.int32, 8),
    "i64": (np.int64, 16),
    "i32x4": (np.int32, None),
}

AXES = ("x", "y", "z")
PLANES = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")

MASK64 = (1 << 64) - 1


# --------------------------------------------------------------------------
# specification
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class Spec:
    """A fully resolved mesh specification.

    ``cells`` counts cubes per axis; every cube is split into six tetrahedra,
    so the cell count is ``6 * nx * ny * nz``.
    """

    name: str
    cells: tuple = (2, 2, 2)
    size: tuple = (100.0, 100.0, 100.0)
    origin: tuple = None
    boundary: tuple = (("all", 1),)
    faults: tuple = ()
    periodic: tuple = (False, False, False)
    group_splits: tuple = ()
    group_base: int = 1
    skew: float = 0.0
    seed: int = 0
    order: str = "lexicographic"
    boundary_format: str = "i32"
    # A seed for ids of the vertices in a random order; 0 numbers them along the
    # lattice. SeisSol numbers the vertices of a cell by their ids (see
    # PUMLReader's canonicalVertexOrder), so the ids decide which face of a
    # cell a face is, and with it the variant of every kernel that works on a
    # face. Along the lattice, every face of a fault plane x = const is face 3
    # of the cell at x < 0 and face 0 or 1 of the other.
    relabel: int = 0
    # rotations of the whole mesh about the origin, applied in turn, each a
    # pair of an axis and an angle in degrees
    rotation: tuple = ()
    # the coordinates of the planes of the lattice along an axis, cells + 1 of
    # them from the origin to the far end, in place of equal spacing: pairs of
    # an axis and the coordinates
    planes: tuple = ()
    # cells of the second order, curved: every node -- the vertices and the
    # midpoints of the edges -- moved by this times the smallest edge of the box
    # times a smooth field periodic over the box (see curve_field), written as
    # PUMGen writes a mesh of gmsh of a higher order. 0 keeps the cells straight
    # and of the first order.
    curve: float = 0.0

    def resolved_origin(self):
        if self.origin is not None:
            return tuple(self.origin)
        return tuple(-0.5 * length for length in self.size)

    def boundary_tags(self):
        """Expand the boundary specification into one tag per outer plane."""
        tags = {}
        for key, tag in self.boundary:
            if key == "all":
                tags.update({plane: tag for plane in PLANES})
            else:
                tags[key] = tag
        for axis, periodic in enumerate(self.periodic):
            if periodic:
                # a periodic face is an interior face; it has a neighbour
                tags[f"{AXES[axis]}min"] = FACE_TYPES["regular"]
                tags[f"{AXES[axis]}max"] = FACE_TYPES["regular"]
        missing = [plane for plane in PLANES if plane not in tags]
        if missing:
            raise ValueError(f"no boundary condition given for {', '.join(missing)}")
        return tags

    def cell_count(self):
        nx, ny, nz = self.cells
        return 6 * nx * ny * nz

    def rotation_matrix(self):
        """The rotation of the mesh, as a matrix that maps the coordinates of
        the lattice to those of the mesh."""
        return rotation_matrix(self.rotation)


def rotation_matrix(rotations):
    """The product of rotations about the coordinate axes, each a pair of an
    axis ("x", "y" or "z") and an angle in degrees, applied in turn: the
    rotation listed first acts first."""
    matrix = np.eye(3)
    for axis, degrees in rotations:
        index = AXES.index(axis)
        angle = math.radians(float(degrees))
        cosine, sine = math.cos(angle), math.sin(angle)
        # right-handed: the rotation about the axis turns the next axis
        # towards the one after it
        first, second = (index + 1) % 3, (index + 2) % 3
        step = np.eye(3)
        step[first, first] = step[second, second] = cosine
        step[second, first] = sine
        step[first, second] = -sine
        # an axis aligned rotation by a multiple of 90 degrees maps the axes
        # onto each other exactly
        step[np.abs(step) < 1e-15] = 0.0
        matrix = step @ matrix
    return matrix


PRESETS = {
    # the smallest thing that is still a mesh: one cube. Every outer plane can
    # carry a different condition, which makes this the natural host for the
    # boundary-condition matrix and for the negative tests.
    "box6": Spec(name="box6", cells=(1, 1, 1)),
    # 2x2x2 cubes: has interior faces, so it exercises the neighbour flux and
    # can be decomposed over up to eight ranks.
    "box48": Spec(name="box48"),
    # same topology, interior vertices displaced. Axis-aligned cubes hide
    # errors in face normals, Jacobians and tensor rotation; this one does not.
    "skew48": Spec(name="skew48", skew=0.2),
    # a fault plane through the centre, giving eight dynamic-rupture faces.
    "fault48": Spec(name="fault48", faults=(("x", None),)),
    "faultskew48": Spec(name="faultskew48", faults=(("x", None),), skew=0.2),
    # two material groups separated by a plane, for material interfaces and
    # (later) multiple configurations.
    "mat48": Spec(name="mat48", group_splits=(("x", None),)),
    # periodic along the propagation direction only: a wave leaves on one side
    # and comes back on the other, so after one period the state must equal the
    # initial state. That is a sharp test which needs no reference data.
    "periodicx72": Spec(
        name="periodicx72", cells=(3, 2, 2), periodic=(True, False, False)
    ),
    # periodic in all directions, for a plane wave without any lateral
    # condition to satisfy. Three cells per axis is the minimum, hence the size.
    "periodic162": Spec(
        name="periodic162", cells=(3, 3, 3), periodic=(True, True, True)
    ),
    # the same with six cells along x, for a plane wave along x whose speed is
    # measured (see damagewave.py)
    "periodic324": Spec(
        name="periodic324", cells=(6, 3, 3), periodic=(True, True, True)
    ),
    # periodic324 with its two halves along x in groups of their own, for two media
    # that meet at two planes: x = 0, and the ends of the period
    "periodic324-halves": Spec(
        name="periodic324-halves",
        cells=(6, 3, 3),
        periodic=(True, True, True),
        group_splits=(("x", None),),
    ),
    # periodic324 with its cells curved, by up to 2 on the 100 of the box, for a
    # build with CURVILINEAR: the box is still periodic, its faces curved
    "periodic324-curved": Spec(
        name="periodic324-curved",
        cells=(6, 3, 3),
        periodic=(True, True, True),
        curve=0.02,
    ),
    # a periodic column along x, for Riemann problems along x whose waves stay
    # clear of each other for a while (see damageriemann.py)
    "column1296": Spec(
        name="column1296",
        cells=(24, 3, 3),
        size=(1000.0, 125.0, 125.0),
        periodic=(True, True, True),
    ),
    # a fault plane across a column that is periodic along the fault and open
    # across it. A fault that starts out uniform stays uniform there: each side
    # radiates a plane shear wave straight away from it, which leaves through
    # the outflow planes, and every point of the fault solves the same ordinary
    # differential equation (see fault1d.py). Three cells per periodic axis are
    # the minimum; two on either side of the fault keep the receivers inside.
    "fault1d": Spec(
        name="fault1d",
        cells=(4, 3, 3),
        size=(400.0 / 3.0, 100.0, 100.0),
        boundary=(("xmin", 5), ("xmax", 5)),
        faults=(("x", None),),
        periodic=(False, True, True),
    ),
    # the same with another medium on either side of the fault: group 1 at
    # x < 0, group 2 at x > 0
    "fault1d-bimaterial": Spec(
        name="fault1d-bimaterial",
        cells=(4, 3, 3),
        size=(400.0 / 3.0, 100.0, 100.0),
        boundary=(("xmin", 5), ("xmax", 5)),
        faults=(("x", None),),
        group_splits=(("x", None),),
        periodic=(False, True, True),
    ),
    # fault1d with a third of the cells in a group of their own, on both sides
    # of the fault, for a fault that crosses from one configuration to another:
    # group 1 at y < -50/3, with a fault receiver in either group
    "fault1d-across": Spec(
        name="fault1d-across",
        cells=(4, 3, 3),
        size=(400.0 / 3.0, 100.0, 100.0),
        boundary=(("xmin", 5), ("xmax", 5)),
        faults=(("x", None),),
        group_splits=(("y", 1),),
        periodic=(False, True, True),
    ),
    # fault1d drawn out across the fault, for anelastic and porous media: the
    # outflow planes absorb the shear wave of the unrelaxed impedance Z_U, and
    # reflect (Z_U - Z) / (Z_U + Z) of one that relaxes to Z. Six cells on
    # either side keep what they reflect from the fault and the receivers for
    # over a hundred milliseconds at the speeds of the cases (see fault1d.py).
    "fault1d-long": Spec(
        name="fault1d-long",
        cells=(12, 3, 3),
        size=(400.0, 100.0, 100.0),
        boundary=(("xmin", 5), ("xmax", 5)),
        faults=(("x", None),),
        periodic=(False, True, True),
    ),
    "fault1d-long-bimaterial": Spec(
        name="fault1d-long-bimaterial",
        cells=(12, 3, 3),
        size=(400.0, 100.0, 100.0),
        boundary=(("xmin", 5), ("xmax", 5)),
        faults=(("x", None),),
        group_splits=(("x", None),),
        periodic=(False, True, True),
    ),
    # the fault1d column drawn out along y, for a rupture front that runs along
    # y: twelve hundred metres let a front faster than the shear waves run
    # ahead of everything its start sends out for some tens of milliseconds
    "fault2d": Spec(
        name="fault2d",
        cells=(4, 36, 3),
        size=(400.0 / 3.0, 1200.0, 100.0),
        boundary=(("xmin", 5), ("xmax", 5)),
        faults=(("x", None),),
        periodic=(False, True, True),
    ),
    # periodic across the fault as well, for a spontaneous rupture: what the
    # fault sends out comes back to it from the other side, as it does to the
    # fault of the spectral boundary integral method of antiplane.py, where no
    # outflow plane could take it without reflecting part of what arrives
    # inclined
    "fault2d-periodic": Spec(
        name="fault2d-periodic",
        cells=(8, 24, 3),
        size=(800.0 / 3.0, 800.0, 100.0),
        faults=(("x", None),),
        periodic=(True, True, True),
    ),
    # the half y > 0 of fault2d-periodic, with free surfaces at y = 0 and at
    # y = 400 in place of the period along y: an antiplane rupture that
    # nucleates about y = 0 is even in y on fault2d-periodic, so that y = 0 and
    # y = +-400 carry no shear traction sigma_yz, as free surfaces do. The
    # rupture breaks the surface along a fault that meets it at right angles.
    "fault2d-surface": Spec(
        name="fault2d-surface",
        cells=(8, 12, 3),
        size=(800.0 / 3.0, 400.0, 100.0),
        origin=(-400.0 / 3.0, 0.0, -50.0),
        boundary=(("ymin", 1), ("ymax", 1)),
        faults=(("x", None),),
        periodic=(True, False, True),
    ),
    # elongated and open on every side: energy has to decay monotonically.
    "open96": Spec(
        name="open96",
        cells=(4, 2, 2),
        size=(200.0, 100.0, 100.0),
        boundary=(("all", 5),),
    ),
}

# The meshes above number their vertices along the lattice, which puts every
# face of a fault plane x = const on face 3 of the cell at x < 0 and on face 0
# or 1 of the other (see Spec.relabel): of the 14 pairs of faces that the
# canonical numbering of SeisSol allows on the two sides of a face, they hold
# two. The same meshes with their vertices numbered at random hold the rest
# (see rupture_face_sides): each seed is the first of the first forty that
# reaches the most pairs, which are all 14 on fault2d-periodic, a pair of its
# own for each of the eight faces of fault48, and 11 on fault1d. box48 takes
# the seed of fault48, so that the two relabelled meshes differ by the tag of
# the fault only, as box48 and fault48 do.
RELABELLED = {"box48": 5, "fault48": 5, "fault1d": 2, "fault2d-periodic": 1}
# the pairs each relabelled mesh reaches; minimesh.py self-test holds it to them
RELABELLED_PAIRS = {"fault48": 8, "fault1d": 11, "fault2d-periodic": 14}
for _name, _seed in RELABELLED.items():
    PRESETS[f"{_name}-relabel"] = replace(
        PRESETS[_name], name=f"{_name}-relabel", relabel=_seed
    )
del _name, _seed

# fault1d with thin cells along the fault, whose time step is less than half
# that of the cells beyond: local time stepping at the rate 2 puts them in a
# cluster of their own, with the rupture, and the cells beyond, with the volume
# receivers, in the next. The fault radiates as on fault1d, and its waves cross
# from one cluster to the other.
PRESETS["fault1d-lts"] = replace(
    PRESETS["fault1d"],
    name="fault1d-lts",
    size=(96.0, 100.0, 100.0),
    planes=(("x", (-48.0, -8.0, 0.0, 8.0, 48.0)),),
)

# fault1d with its cells curved, by up to 2 on the 100 of the box, for a build
# with CURVILINEAR: the fault plane and the outflow planes bend (see curve_field,
# which moves a plane x = const along x by an amount that depends on y and z)
PRESETS["fault1d-curved"] = replace(
    PRESETS["fault1d"], name="fault1d-curved", curve=0.02
)
# and periodic across the fault as well, with no boundary: a uniform stress has no
# divergence there, so a locked fault in it has to leave it as it is, wherever its
# lift and the faces of the curved cells around it agree
PRESETS["fault1d-periodic-curved"] = replace(
    PRESETS["fault1d"],
    name="fault1d-periodic-curved",
    boundary=(),
    periodic=(True, True, True),
    curve=0.02,
)

# box48-relabel with a layer of thin cells, which local time stepping puts in a
# cluster of their own, as those of fault1d-lts.
PRESETS["box48-lts"] = replace(
    PRESETS["box48-relabel"], name="box48-lts", planes=(("x", (-50.0, -42.0, 50.0)),)
)

# two material groups separated by a plane, the cells of the near one so thin that
# the plane also separates two clusters of local time stepping, whichever side is
# of the higher order. A step carries what happens at the outer ends of the mesh
# across one cell: three layers of cubes to each side of the plane keep it from
# the receivers next to the plane for six steps. One of the receivers of the
# cases lies in the near half, the others in the far one.
PRESETS["mat324-lts"] = Spec(
    name="mat324-lts",
    cells=(6, 3, 3),
    size=(186.0, 100.0, 100.0),
    origin=(-52.0, -50.0, -50.0),
    boundary=(("xmin", 5), ("xmax", 5)),
    group_splits=(("x", None),),
    periodic=(False, True, True),
    planes=(("x", (-52.0, -47.0, -42.0, -37.0, 20.0, 77.0, 134.0)),),
)

# fault1d turned in space, for a fault that dips by 60 or 30 degrees and a
# horizontal one, each of which strikes along no axis. A turn about x first
# turns the lattice within the fault plane, so that the strike and the dip of
# SeisSol do not run along it either; the horizontal fault takes the strike
# that docs/left-lateral-right-lateral-normal-reverse.rst states for it.
TURNED = {
    "dip60": (("x", 20.0), ("y", 30.0), ("z", 25.0)),
    "dip30": (("x", -35.0), ("y", 60.0), ("z", -40.0)),
    "flat": (("y", 90.0), ("z", 25.0)),
}
for _name, _rotation in TURNED.items():
    PRESETS[f"fault1d-{_name}"] = replace(
        PRESETS["fault1d"], name=f"fault1d-{_name}", rotation=_rotation
    )
del _name, _rotation


# --------------------------------------------------------------------------
# construction
# --------------------------------------------------------------------------


@dataclass
class Mesh:
    spec: Spec
    coords: np.ndarray  # (nv, 3) float64
    lattice: np.ndarray  # (nv, 3) int, the structured index of each vertex
    connect: np.ndarray  # (nc, 4) int
    tags: np.ndarray  # (nc, 4) int, in PUML face order
    groups: np.ndarray  # (nc,) int
    identify: np.ndarray = None  # (nv,) int, only for periodic meshes
    # (nc, 6, 3) float64, the nodes of a cell of the second order beyond its
    # vertices in the order of gmsh, only for curved meshes (Spec.curve)
    nodes: np.ndarray = None


# the edges of a tetrahedron in the order of gmsh, each from its first vertex to
# its second: the nodes of a cell of the second order beyond its vertices
GMSH_EDGES = ((0, 1), (1, 2), (2, 0), (3, 0), (3, 2), (3, 1))


def curve_field(points, lower, size, amplitude):
    """The field the nodes of a curved mesh are moved by: `amplitude` times
    the smallest edge of the box times

        (sin(2 pi y + 0.3) cos(2 pi z), cos(2 pi x - 0.2) sin(2 pi z + 0.5),
         sin(2 pi x + 0.7) cos(2 pi y - 0.4))

    in the coordinates of the box scaled to the unit cube. No component depends
    on its own coordinate, so a plane x = const moves along x by an amount that
    depends on y and z alone: the planes at the two ends of a periodic box stay
    translates of each other, and become curved."""
    size = np.asarray(size, dtype=np.float64)
    u = 2.0 * np.pi * (points - np.asarray(lower, dtype=np.float64)) / size
    x, y, z = u[:, 0], u[:, 1], u[:, 2]
    return (
        amplitude
        * size.min()
        * np.stack(
            [
                np.sin(y + 0.3) * np.cos(z),
                np.cos(x - 0.2) * np.sin(z + 0.5),
                np.sin(x + 0.7) * np.cos(y - 0.4),
            ],
            axis=1,
        )
    )


def _jitter(index, axis, seed):
    """A deterministic value in [-1, 1) from an integer lattice position.

    Hashing rather than seeding a PRNG keeps the displacement of a vertex
    independent of iteration order and of the mesh it appears in, so the same
    vertex is displaced identically in a 2x2x2 and a 4x4x4 mesh.
    """
    value = (
        int(index[0]) * 73856093
        ^ int(index[1]) * 19349663
        ^ int(index[2]) * 83492791
        ^ (axis + 1) * 2654435761
        ^ seed * 40503
    ) & MASK64
    value = ((value ^ (value >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    value = ((value ^ (value >> 27)) * 0x94D049BB133111EB) & MASK64
    value ^= value >> 31
    return (value / float(1 << 64)) * 2.0 - 1.0


def _preserved_planes(spec):
    """Grid indices per axis whose plane must stay flat.

    The outer planes stay flat so that a free surface really is a plane, and
    fault and group-split planes stay flat so that a half-space description in
    easi matches the mesh. Everything else may move.
    """
    preserved = [set() for _ in AXES]
    for axis, count in enumerate(spec.cells):
        preserved[axis].update({0, count})
    for axis, index in _normalise_planes(spec, spec.faults):
        preserved[axis].add(index)
    for axis, index in _normalise_planes(spec, spec.group_splits):
        preserved[axis].add(index)
    return preserved


def _normalise_planes(spec, planes):
    """Resolve ``(axis, index)`` entries, filling in the centre for ``None``."""
    resolved = []
    for axis_name, index in planes:
        axis = AXES.index(axis_name)
        count = spec.cells[axis]
        if index is None:
            if count % 2 != 0:
                raise ValueError(
                    f"cannot centre a plane along {axis_name}: {count} cells is odd"
                )
            index = count // 2
        if not 0 < index < count:
            raise ValueError(
                f"plane index {index} along {axis_name} is not interior "
                f"(expected 0 < index < {count})"
            )
        resolved.append((axis, index))
    return tuple(resolved)


def _vertices(spec):
    nx, ny, nz = spec.cells
    size = np.asarray(spec.size, dtype=np.float64)
    origin = np.asarray(spec.resolved_origin(), dtype=np.float64)
    counts = np.asarray(spec.cells, dtype=np.int64)
    spacing = size / counts

    lattice = np.array(
        [
            (i, j, k)
            for i in range(nx + 1)
            for j in range(ny + 1)
            for k in range(nz + 1)
        ],
        dtype=np.int64,
    )
    coords = origin + lattice * spacing
    for axis, planes in spec.planes:
        index = AXES.index(axis)
        planes = np.asarray(planes, dtype=np.float64)
        ends = (origin[index], origin[index] + size[index])
        if planes.size != spec.cells[index] + 1 or not np.all(np.diff(planes) > 0.0):
            raise ValueError(
                f"{spec.name}: the planes along {axis} have to be "
                f"{spec.cells[index] + 1} increasing coordinates"
            )
        if not np.allclose((planes[0], planes[-1]), ends, rtol=0.0, atol=1e-9):
            raise ValueError(
                f"{spec.name}: the planes along {axis} have to span the size from the origin"
            )
        coords[:, index] = planes[lattice[:, index]]

    if spec.skew != 0.0:
        preserved = _preserved_planes(spec)
        # a periodic pair of vertices has to be displaced identically, so the
        # jitter is taken from the reduced index
        reduced = lattice.copy()
        for axis, periodic in enumerate(spec.periodic):
            if periodic:
                reduced[:, axis] %= spec.cells[axis]
        for vertex in range(lattice.shape[0]):
            for axis in range(3):
                if lattice[vertex, axis] in preserved[axis]:
                    continue
                offset = _jitter(reduced[vertex], axis, spec.seed)
                coords[vertex, axis] += spec.skew * spacing[axis] * offset

    return coords, lattice


def _vertex_ids(spec):
    nx, ny, nz = spec.cells

    def vid(i, j, k):
        return (i * (ny + 1) + j) * (nz + 1) + k

    return vid


def _kuhn_cells(spec):
    """Split every cube into six tetrahedra (Kuhn/Freudenthal).

    Each tetrahedron follows one of the six monotone paths from the lowest to
    the highest cube corner. The resulting triangulation is conforming across
    cube faces because the diagonal on a shared face is determined by the
    global lattice order, which is translation invariant. It also puts a face
    on every cube face and nowhere else inside a coordinate plane, so a fault
    plane on the grid catches exactly the faces meant for it.
    """
    nx, ny, nz = spec.cells
    vid = _vertex_ids(spec)
    cells = []
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                base = np.array((i, j, k), dtype=np.int64)
                for path in permutations(range(3)):
                    corners = [base.copy()]
                    walk = base.copy()
                    for axis in path[:2]:
                        walk = walk.copy()
                        walk[axis] += 1
                        corners.append(walk)
                    corners.append(base + 1)
                    cells.append(((i, j, k), tuple(vid(*c) for c in corners)))
    return cells


def _morton(index):
    code = 0
    for bit in range(21):
        for axis in range(3):
            code |= ((int(index[axis]) >> bit) & 1) << (3 * bit + axis)
    return code


def _sort_cells(cells, order):
    if order == "lexicographic":
        key = lambda entry: entry[0]  # noqa: E731
    elif order == "morton":
        key = lambda entry: _morton(entry[0])  # noqa: E731
    elif order.startswith("slab-") and order[5:] in AXES:
        axis = AXES.index(order[5:])
        key = lambda entry: (  # noqa: E731
            entry[0][axis],
            entry[0],
        )
    else:
        raise ValueError(f"unknown cell order: {order}")
    return sorted(range(len(cells)), key=lambda n: (key(cells[n]), n))


def _fix_orientation(coords, connect):
    """Make every tetrahedron right-handed, as SeisSol requires."""
    edges = coords[connect[:, 1:]] - coords[connect[:, 0]][:, None, :]
    volume = np.linalg.det(edges)
    flipped = volume < 0.0
    connect[flipped, 2], connect[flipped, 3] = (
        connect[flipped, 3],
        connect[flipped, 2].copy(),
    )
    return connect


def _assign_tags(spec, connect, lattice):
    """Derive one boundary tag per face from the structured index.

    Working on integer lattice indices instead of coordinates keeps this exact:
    a face lies on a plane if and only if its three vertices share the index
    along that axis, no tolerance involved. Since the tags are derived after
    the orientation fix, a flipped tetrahedron cannot silently move a tag to
    the wrong slot.
    """
    plane_tags = spec.boundary_tags()
    faults = dict(_normalise_planes(spec, spec.faults))
    tags = np.zeros((connect.shape[0], 4), dtype=np.int64)

    for slot, local in enumerate(FACE_VERTICES):
        face = lattice[connect[:, local]]  # (nc, 3 vertices, 3 axes)
        for axis in range(3):
            column = face[:, :, axis]
            flat = (column[:, 0] == column[:, 1]) & (column[:, 1] == column[:, 2])
            plane = column[:, 0]
            on_min = flat & (plane == 0)
            on_max = flat & (plane == spec.cells[axis])
            tags[on_min, slot] = plane_tags[f"{AXES[axis]}min"]
            tags[on_max, slot] = plane_tags[f"{AXES[axis]}max"]
            if axis in faults:
                on_fault = flat & (plane == faults[axis])
                tags[on_fault, slot] = FACE_TYPES["dynamic-rupture"]
    return tags


def _assign_groups(spec, cubes):
    splits = _normalise_planes(spec, spec.group_splits)
    groups = np.full(len(cubes), spec.group_base, dtype=np.int64)
    for offset, (axis, index) in enumerate(splits):
        beyond = np.array([cube[axis] >= index for cube in cubes])
        groups += beyond.astype(np.int64) << offset
    return groups


def _assign_identify(spec, lattice):
    if not any(spec.periodic):
        return None
    dims = [
        spec.cells[axis] if periodic else spec.cells[axis] + 1
        for axis, periodic in enumerate(spec.periodic)
    ]
    reduced = lattice.copy()
    for axis, periodic in enumerate(spec.periodic):
        if periodic:
            reduced[:, axis] %= spec.cells[axis]
    return (reduced[:, 0] * dims[1] + reduced[:, 1]) * dims[2] + reduced[:, 2]


def _relabel(spec, coords, lattice, connect):
    """Give the vertices new ids in a random order, seeded by spec.relabel.

    The vertices keep their positions and the cells their vertices; only the
    ids change, and with them the order in which SeisSol numbers the vertices
    of a cell. Returns the coordinates, the lattice positions and the
    connectivity under the new ids, and a map of the classes of identified
    vertices of a periodic mesh to new ids, since SeisSol takes those as the
    ids of the vertices there."""
    new_of_old = _shuffled(lattice, spec.relabel)
    relabelled_coords = np.empty_like(coords)
    relabelled_coords[new_of_old] = coords
    relabelled_lattice = np.empty_like(lattice)
    relabelled_lattice[new_of_old] = lattice
    classes = None
    if any(spec.periodic):
        dims = [
            spec.cells[axis] if periodic else spec.cells[axis] + 1
            for axis, periodic in enumerate(spec.periodic)
        ]
        reduced = np.array(
            [
                (i, j, k)
                for i in range(dims[0])
                for j in range(dims[1])
                for k in range(dims[2])
            ],
            dtype=np.int64,
        )
        # the classes are numbered as _assign_identify numbers them
        classes = _shuffled(reduced, spec.relabel + 1)
    return relabelled_coords, relabelled_lattice, new_of_old[connect], classes


def _shuffled(points, seed):
    """New ids for lattice points, in an order that a hash of each point and
    the seed fixes, so that it depends on neither the order in which they are
    listed nor a random number generator of a library; returns the new id of
    each point."""
    keys = [_jitter(point, 3, seed) for point in points]
    order = sorted(range(len(keys)), key=lambda n: (keys[n], n))
    new_of_old = np.empty(len(keys), dtype=np.int64)
    new_of_old[order] = np.arange(len(keys))
    return new_of_old


def build(spec):
    """Build a mesh from a specification."""
    coords, lattice = _vertices(spec)
    cells = _kuhn_cells(spec)
    permutation = _sort_cells(cells, spec.order)
    cubes = [cells[n][0] for n in permutation]
    connect = np.array([cells[n][1] for n in permutation], dtype=np.int64)
    connect = _fix_orientation(coords, connect)
    classes = None
    if spec.relabel:
        coords, lattice, connect, classes = _relabel(spec, coords, lattice, connect)
    identify = _assign_identify(spec, lattice)
    if classes is not None:
        identify = classes[identify]
    if spec.rotation:
        # a rotation keeps the orientation of the cells, and the lattice, from
        # which the tags and the periodicity follow
        coords = coords @ spec.rotation_matrix().T
    nodes = None
    if spec.curve:
        if spec.rotation:
            raise ValueError(f"{spec.name}: a curved mesh is not rotated")
        lower = spec.resolved_origin()
        midpoints = np.stack(
            [
                0.5 * (coords[connect[:, a]] + coords[connect[:, b]])
                for a, b in GMSH_EDGES
            ],
            axis=1,
        )
        flat = midpoints.reshape(-1, 3)
        nodes = (flat + curve_field(flat, lower, spec.size, spec.curve)).reshape(
            midpoints.shape
        )
        coords = coords + curve_field(coords, lower, spec.size, spec.curve)
    return Mesh(
        spec=spec,
        coords=coords,
        lattice=lattice,
        connect=connect,
        tags=_assign_tags(spec, connect, lattice),
        groups=_assign_groups(spec, cubes),
        identify=identify,
        nodes=nodes,
    )


# the local vertices of the SeisSol faces of a cell in its canonical order
# (MeshTools::FACE2NODES); face s lies opposite the vertex 3 - s
SEISSOL_FACE_NODES = ((0, 2, 1), (0, 1, 3), (0, 3, 2), (1, 2, 3))


def _canonical_order(topology_ids, points):
    """The canonical local numbering of a cell as SeisSol's
    PUMLReader::canonicalVertexOrder takes it: sorted by topological id, with
    slots 2 and 3 swapped where the sorted cell is positively oriented."""
    order = sorted(range(4), key=lambda local: int(topology_ids[local]))
    matrix = np.ones((4, 4))
    matrix[:, :3] = points[order]
    if np.linalg.det(matrix) >= 0.0:
        order[2], order[3] = order[3], order[2]
    return order


def rupture_face_sides(coords, connect, tags, identify, reference):
    """The SeisSol faces that the rupture faces are on their plus and on their
    minus side, counted per pair (plus, minus).

    SeisSol numbers the faces of a cell by its canonical vertex order, and
    takes the side of a rupture face on which the point `reference` lies as
    its plus side (MeshReader::extractFaultInformation, refPointMethod 0).
    Faces that the point does not tell apart are not counted."""
    topology = np.arange(coords.shape[0]) if identify is None else identify
    rupture = FACE_TYPES["dynamic-rupture"]
    owners = {}
    for cell, slot in zip(*np.nonzero(tags == rupture)):
        key = tuple(
            sorted(int(topology[connect[cell, k]]) for k in FACE_VERTICES[slot])
        )
        owners.setdefault(key, []).append(int(cell))
    pairs = collections.Counter()
    for key, cells in owners.items():
        if len(cells) != 2:
            continue
        sides = []
        for cell in cells:
            order = _canonical_order(topology[connect[cell]], coords[connect[cell]])
            local = [int(connect[cell, k]) for k in order]
            missing = [k for k in range(4) if int(topology[local[k]]) not in key]
            side = 3 - missing[0]
            points = coords[local]
            first, second, third = SEISSOL_FACE_NODES[side]
            normal = np.cross(
                points[second] - points[first], points[third] - points[first]
            )
            towards_reference = np.dot(reference - points[first], normal)
            towards_cell = np.dot(points[missing[0]] - points[first], normal)
            sides.append((side, towards_reference * towards_cell > 0.0))
        if sides[0][1] == sides[1][1]:
            continue
        plus, minus = sides if sides[0][1] else sides[::-1]
        pairs[(plus[0], minus[0])] += 1
    return pairs


# --------------------------------------------------------------------------
# encoding and writing
# --------------------------------------------------------------------------


def encode_boundary(tags, boundary_format):
    dtype, bits = BOUNDARY_FORMATS[boundary_format]
    if bits is None:
        return tags.astype(dtype)
    limit = 1 << bits
    if tags.max(initial=0) >= limit:
        raise ValueError(f"boundary tag does not fit into {bits} bits")
    packed = np.zeros(tags.shape[0], dtype=np.int64)
    for slot in range(4):
        packed |= tags[:, slot] << (bits * slot)
    return packed.astype(dtype)


def decode_boundary(raw, boundary_format):
    """Undo :func:`encode_boundary`, the way SeisSol's reader does."""
    _, bits = BOUNDARY_FORMATS[boundary_format]
    if bits is None:
        return np.asarray(raw, dtype=np.int64)
    values = np.asarray(raw)
    # the reader interprets the packed word as unsigned
    unsigned = values.astype(np.uint64 if bits == 16 else np.uint32)
    mask = (1 << bits) - 1
    return np.stack(
        [(unsigned >> np.uint32(bits * slot)) & mask for slot in range(4)],
        axis=1,
    ).astype(np.int64)


def write(mesh, path):
    """Write the mesh as PUML/HDF5, matching what PUMgen produces."""
    import h5py

    spec = mesh.spec
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    ascii_str = h5py.string_dtype(encoding="ascii")

    with h5py.File(path, "w") as handle:
        handle.create_dataset("connect", data=mesh.connect.astype(np.uint64))
        handle.create_dataset("geometry", data=mesh.coords.astype(np.float64))
        handle.create_dataset("group", data=mesh.groups.astype(np.int32))
        handle.create_dataset(
            "boundary", data=encode_boundary(mesh.tags, spec.boundary_format)
        )
        handle.attrs.create("boundary-format", spec.boundary_format, dtype=ascii_str)
        if mesh.identify is None:
            handle.attrs.create("topology-format", "geometric", dtype=ascii_str)
        else:
            handle.create_dataset("identify", data=mesh.identify.astype(np.uint64))
            handle.attrs.create("topology-format", "identify-vertex", dtype=ascii_str)
        if mesh.nodes is not None:
            # as PUMGen writes the cells of a mesh of gmsh of a higher order
            cells, count = mesh.nodes.shape[0], mesh.nodes.shape[1]
            nodes = handle.create_dataset(
                "geometry_ho", data=mesh.nodes.reshape(-1).astype(np.float64)
            )
            nodes.attrs.create("node-ordering", "gmsh", dtype=ascii_str)
            handle.create_dataset(
                "geometry_ho_offsets",
                data=np.arange(cells + 1, dtype=np.uint64) * np.uint64(3 * count),
            )
            handle.create_dataset("order", data=np.full(cells, 2, dtype=np.uint8))
    return path


def write_xdmf(mesh, mesh_path, path):
    """Write a minimal XDMF next to the mesh, for looking at it in ParaView."""
    cells, vertices = mesh.connect.shape[0], mesh.coords.shape[0]
    name = Path(mesh_path).name
    path = Path(path)
    path.write_text(
        '<?xml version="1.0" ?>\n'
        '<Xdmf Version="2.0">\n'
        " <Domain>\n"
        f'  <Grid Name="{mesh.spec.name}">\n'
        f'   <Topology TopologyType="Tetrahedron" NumberOfElements="{cells}">\n'
        f'    <DataItem NumberType="UInt" Precision="8" Format="HDF" Dimensions="{cells} 4">'
        f"{name}:/connect</DataItem>\n"
        "   </Topology>\n"
        '   <Geometry GeometryType="XYZ">\n'
        f'    <DataItem NumberType="Float" Precision="8" Format="HDF" Dimensions="{vertices} 3">'
        f"{name}:/geometry</DataItem>\n"
        "   </Geometry>\n"
        '   <Attribute Name="group" Center="Cell">\n'
        f'    <DataItem NumberType="Int" Precision="4" Format="HDF" Dimensions="{cells}">'
        f"{name}:/group</DataItem>\n"
        "   </Attribute>\n"
        "  </Grid>\n"
        " </Domain>\n"
        "</Xdmf>\n",
        encoding="utf-8",
    )
    return path


def manifest(mesh, mesh_path):
    """Describe the mesh, including a hash of every dataset.

    A reference snapshot records this identifier. If the mesh changes, the
    comparison fails with a clear reason instead of looking like a drift in the
    numerics.
    """
    digests = {}
    arrays = [
        ("connect", mesh.connect.astype(np.uint64)),
        ("geometry", mesh.coords.astype(np.float64)),
        ("group", mesh.groups.astype(np.int32)),
        ("boundary", encode_boundary(mesh.tags, mesh.spec.boundary_format)),
    ]
    if mesh.nodes is not None:
        arrays.append(("geometry_ho", mesh.nodes.reshape(-1).astype(np.float64)))
    for name, array in arrays:
        digests[name] = hashlib.sha256(
            np.ascontiguousarray(array).tobytes()
        ).hexdigest()
    combined = hashlib.sha256(
        "".join(digests[key] for key in sorted(digests)).encode("ascii")
    ).hexdigest()
    tags, counts = np.unique(mesh.tags, return_counts=True)
    info = {
        "name": mesh.spec.name,
        "mesh-id": combined[:16],
        "spec": asdict(mesh.spec),
        "cells": int(mesh.connect.shape[0]),
        "vertices": int(mesh.coords.shape[0]),
        "file": Path(mesh_path).name,
        "face-slot-tags": {
            str(int(tag)): int(count) for tag, count in zip(tags, counts)
        },
        "datasets": digests,
    }
    if mesh.spec.rotation:
        # what maps the coordinates of the lattice to those of the mesh, for
        # the runner, which turns the case with the mesh
        info["rotation"] = mesh.spec.rotation_matrix().tolist()
    if np.any(mesh.tags == FACE_TYPES["dynamic-rupture"]):
        info["rupture-face-sides"] = {
            f"{plus}/{minus}": count
            for (plus, minus), count in sorted(rupture_sides_of(mesh).items())
        }
    return info


# the reference point of the cases (XRef = -1e5), which makes the side x < 0
# of a fault plane x = const its plus side
SUITE_REFERENCE_POINT = (-1.0e5, 0.0, 0.0)


def rupture_sides_of(mesh):
    """rupture_face_sides of a generated mesh, for the reference point of the
    cases, rotated with the mesh."""
    reference = mesh.spec.rotation_matrix() @ np.array(SUITE_REFERENCE_POINT)
    return rupture_face_sides(
        mesh.coords, mesh.connect, mesh.tags, mesh.identify, reference
    )


# --------------------------------------------------------------------------
# validation
# --------------------------------------------------------------------------


class Report:
    def __init__(self, label):
        self.label = label
        self.failures = []
        self.notes = []

    def require(self, condition, message):
        if not condition:
            self.failures.append(message)
        return condition

    def note(self, message):
        self.notes.append(message)

    def ok(self):
        return not self.failures

    def show(self, stream=sys.stdout):
        status = "ok" if self.ok() else "FAILED"
        print(f"[{status}] {self.label}", file=stream)
        for note in self.notes:
            print(f"    {note}", file=stream)
        for failure in self.failures:
            print(f"    error: {failure}", file=stream)


def face_map(connect):
    """Map each face, identified by its sorted vertex triple, to its owners."""
    owners = {}
    for cell in range(connect.shape[0]):
        for slot, local in enumerate(FACE_VERTICES):
            key = tuple(sorted(int(connect[cell, index]) for index in local))
            owners.setdefault(key, []).append((cell, slot))
    return owners


def block_distribution(entities, ranks):
    """The contiguous distribution PUML applies when reading a mesh.

    The first ``entities % ranks`` ranks take one entity more than the rest,
    so the sizes are not simply an even split; a test that reasons about which
    cell ends up on which rank has to use this and not something close to it.
    """
    per_rank, missing = divmod(entities, ranks)
    return [per_rank + 1] * missing + [per_rank] * (ranks - missing)


def validate(coords, connect, tags, groups, identify, label, rank_counts=(2, 3, 4)):
    """Check everything SeisSol will later assume about the mesh."""
    report = Report(label)
    cells, vertices = connect.shape[0], coords.shape[0]
    report.note(f"{cells} cells, {vertices} vertices")

    report.require(
        connect.min() >= 0 and connect.max() < vertices,
        "connectivity references a vertex outside /geometry",
    )
    used = np.unique(connect)
    if used.size != vertices:
        report.note(f"{vertices - used.size} vertices are unused")

    edges = coords[connect[:, 1:]] - coords[connect[:, 0]][:, None, :]
    volume = np.linalg.det(edges) / 6.0
    report.require(
        bool(np.all(volume > 0.0)),
        f"{int(np.sum(volume <= 0.0))} cells are degenerate or left-handed",
    )
    if np.all(volume > 0.0):
        report.note(f"volume ratio max/min = {volume.max() / volume.min():.3f}")

    # face topology. On a periodic mesh the neighbour relation only exists
    # after the vertices have been identified, which is what SeisSol builds its
    # topology mesh from, so the checks below have to see the identified mesh.
    topology = connect if identify is None else identify[connect]
    owners = face_map(topology)
    overfull = {key: owner for key, owner in owners.items() if len(owner) > 2}
    report.require(
        not overfull, f"{len(overfull)} faces are shared by more than two cells"
    )

    # the boundary surface has to be closed: every edge of it is used twice
    boundary_edges = {}
    for key, owner in owners.items():
        if len(owner) != 1:
            continue
        for a in range(3):
            edge = tuple(sorted((key[a], key[(a + 1) % 3])))
            boundary_edges[edge] = boundary_edges.get(edge, 0) + 1
    dangling = [edge for edge, count in boundary_edges.items() if count != 2]
    report.require(not dangling, f"{len(dangling)} edges leave the surface open")

    # the check SeisSol performs itself
    interior_mismatch = 0
    exterior_mismatch = 0
    unknown = set()
    for key, owner in owners.items():
        shared = len(owner) == 2
        for cell, slot in owner:
            tag = int(tags[cell, slot])
            if tag not in FACE_TYPES.values():
                unknown.add(tag)
            elif tag in INTERNAL_FACE_TYPES and not shared:
                interior_mismatch += 1
            elif tag not in INTERNAL_FACE_TYPES and shared:
                exterior_mismatch += 1
    report.require(
        interior_mismatch == 0,
        f"{interior_mismatch} interior faces (regular/rupture) have no neighbour",
    )
    report.require(
        exterior_mismatch == 0,
        f"{exterior_mismatch} exterior faces have a neighbour",
    )
    report.require(not unknown, f"unknown boundary tags: {sorted(unknown)}")

    # count physical faces, not slots: an interior face is seen by two cells
    names = {value: key for key, value in FACE_TYPES.items()}
    per_tag = {}
    for owner in owners.values():
        tag = int(tags[owner[0][0], owner[0][1]])
        per_tag[tag] = per_tag.get(tag, 0) + 1
    report.note(
        "faces: "
        + ", ".join(
            f"{names.get(tag, tag)}={count}" for tag, count in sorted(per_tag.items())
        )
    )

    if identify is not None:
        report.require(
            identify.shape[0] == vertices,
            "/identify does not have one entry per vertex",
        )
        merged = vertices - int(np.unique(identify).size)
        report.require(merged > 0, "/identify is present but merges no vertices")
        report.note(f"{merged} vertices merged by periodicity")

    # contiguous decomposition, which is what PUML's `none` partitioner uses
    for ranks in rank_counts:
        if ranks > cells:
            continue
        sizes = block_distribution(cells, ranks)
        report.require(
            all(size > 0 for size in sizes), f"a rank would be empty at {ranks} ranks"
        )
        rank_of = np.repeat(np.arange(ranks), sizes)
        cut = sum(
            1
            for owner in owners.values()
            if len(owner) == 2 and rank_of[owner[0][0]] != rank_of[owner[1][0]]
        )
        report.note(f"{ranks} ranks: {sizes} cells, {cut} faces cut")

    if cells > 200:
        report.note(f"{cells} cells is beyond what this tooling is meant for")
    return report


def infer_formats(handle, boundary_format=None):
    """Resolve the boundary and topology format the way SeisSol does.

    Meshes written before the attributes existed carry neither, and SeisSol
    then guesses: rank 2 means one entry per face, rank 1 means a packed
    32-bit word. The guess cannot distinguish a packed 64-bit word, and the
    topology guess does not work at all (it looks for an attribute named
    ``identify`` where the dataset is), so a mesh without the attributes is
    reported here as the ambiguity it is.
    """
    warnings = []

    given = handle.attrs.get("boundary-format")
    if isinstance(given, bytes):
        given = given.decode("ascii")
    if boundary_format is not None:
        resolved = boundary_format
        if given is not None and given != boundary_format:
            warnings.append(
                f"boundary-format attribute says {given!r}, overridden with "
                f"{boundary_format!r}"
            )
    elif given is not None:
        resolved = given
    else:
        rank = handle["boundary"].ndim
        resolved = "i32x4" if rank == 2 else "i32"
        warnings.append(
            f"no boundary-format attribute; assuming {resolved!r} from rank {rank}, "
            "as SeisSol does"
        )
        if rank == 1 and handle["boundary"].dtype.itemsize == 8:
            warnings.append(
                "the packed word is 64 bit wide, so the assumption above is "
                "probably wrong; pass --boundary-format i64"
            )

    topology = handle.attrs.get("topology-format")
    if isinstance(topology, bytes):
        topology = topology.decode("ascii")

    return resolved, topology, warnings


def validate_file(path, label=None, boundary_format=None):
    """Validate a written mesh by reading it back."""
    import h5py

    path = Path(path)
    report = Report(label or str(path))
    with h5py.File(path, "r") as handle:
        for name in ("connect", "geometry", "group", "boundary"):
            if name not in handle:
                report.require(False, f"/{name} is missing")
                return report
        resolved, topology, warnings = infer_formats(handle, boundary_format)
        report.require(
            resolved in BOUNDARY_FORMATS, f"unknown boundary format {resolved!r}"
        )
        if not report.ok():
            return report
        connect = handle["connect"][:].astype(np.int64)
        coords = handle["geometry"][:]
        groups = handle["group"][:]
        raw = handle["boundary"][:]
        identify = handle["identify"][:] if "identify" in handle else None

    tags = decode_boundary(raw, resolved)
    inner = validate(coords, connect, tags, groups, identify, label or str(path))
    inner.notes.insert(0, f"boundary format {resolved}")
    for warning in warnings:
        inner.notes.append(f"warning: {warning}")

    if identify is not None and topology != "identify-vertex":
        # SeisSol's fallback looks for an *attribute* named identify, not the
        # dataset, so without the attribute it silently treats the mesh as
        # non-periodic and computes something else without complaining
        inner.failures.append(
            "/identify is present but topology-format is "
            f"{topology!r}; SeisSol would ignore the periodicity"
        )
    elif identify is None and topology == "identify-vertex":
        inner.failures.append(
            "topology-format claims identify-vertex but /identify is missing"
        )

    inner.failures = report.failures + inner.failures
    return inner


# --------------------------------------------------------------------------
# command line
# --------------------------------------------------------------------------


def _parse_triple(text, cast):
    parts = text.replace(",", " ").split()
    if len(parts) != 3:
        raise argparse.ArgumentTypeError(f"expected three values, got {text!r}")
    return tuple(cast(part) for part in parts)


def _parse_tag(text):
    if text in FACE_TYPES:
        return FACE_TYPES[text]
    try:
        return int(text)
    except ValueError as error:
        raise argparse.ArgumentTypeError(
            f"unknown boundary condition {text!r}; use a number or one of "
            + ", ".join(sorted(FACE_TYPES))
        ) from error


def _parse_boundary(entries):
    parsed = []
    for entry in entries:
        for item in entry.split(","):
            if not item:
                continue
            if "=" not in item:
                raise argparse.ArgumentTypeError(
                    f"expected plane=condition, got {item!r}"
                )
            plane, tag = item.split("=", 1)
            if plane not in PLANES and plane != "all":
                raise argparse.ArgumentTypeError(
                    f"unknown plane {plane!r}; use all or one of {', '.join(PLANES)}"
                )
            parsed.append((plane, _parse_tag(tag)))
    return tuple(parsed)


def _parse_plane(entries):
    parsed = []
    for entry in entries:
        for item in entry.split(","):
            if not item:
                continue
            axis, _, index = item.partition("=")
            if axis not in AXES:
                raise argparse.ArgumentTypeError(f"unknown axis {axis!r}")
            parsed.append((axis, int(index) if index else None))
    return tuple(parsed)


def _apply_overrides(spec, args):
    changes = {}
    if args.cells is not None:
        changes["cells"] = args.cells
    if args.size is not None:
        changes["size"] = args.size
    if args.origin is not None:
        changes["origin"] = args.origin
    if args.bc:
        changes["boundary"] = spec.boundary + _parse_boundary(args.bc)
    if args.fault:
        changes["faults"] = _parse_plane(args.fault)
    if args.group_split:
        changes["group_splits"] = _parse_plane(args.group_split)
    if args.group_base is not None:
        changes["group_base"] = args.group_base
    if args.periodic:
        axes = _parse_plane(args.periodic)
        changes["periodic"] = tuple(
            any(AXES[axis] == name for name, _ in axes) for axis in range(3)
        )
    if args.skew is not None:
        changes["skew"] = args.skew
    if args.seed is not None:
        changes["seed"] = args.seed
    if args.order is not None:
        changes["order"] = args.order
    if args.boundary_format is not None:
        changes["boundary_format"] = args.boundary_format
    return replace(spec, **changes) if changes else spec


def _add_override_arguments(parser):
    parser.add_argument("--cells", type=lambda t: _parse_triple(t, int))
    parser.add_argument("--size", type=lambda t: _parse_triple(t, float))
    parser.add_argument("--origin", type=lambda t: _parse_triple(t, float))
    parser.add_argument(
        "--bc",
        action="append",
        default=[],
        metavar="PLANE=COND",
        help="boundary condition per plane, e.g. xmin=free-surface or all=5",
    )
    parser.add_argument(
        "--fault",
        action="append",
        default=[],
        metavar="AXIS[=INDEX]",
        help="rupture plane at a grid index, centred if the index is omitted",
    )
    parser.add_argument(
        "--group-split", action="append", default=[], metavar="AXIS[=INDEX]"
    )
    parser.add_argument("--group-base", type=int)
    parser.add_argument(
        "--periodic", action="append", default=[], metavar="AXIS", help="identify axis"
    )
    parser.add_argument("--skew", type=float, help="displacement as a fraction of h")
    parser.add_argument("--seed", type=int)
    parser.add_argument(
        "--order",
        choices=("lexicographic", "morton", "slab-x", "slab-y", "slab-z"),
        help="cell order, which fixes the contiguous MPI decomposition",
    )
    parser.add_argument("--boundary-format", choices=sorted(BOUNDARY_FORMATS))


def _command_list(args):
    for name, spec in PRESETS.items():
        details = [f"{spec.cell_count()} cells"]
        if spec.skew:
            details.append(f"skew {spec.skew}")
        if spec.faults:
            details.append("fault")
        if any(spec.periodic):
            details.append("periodic")
        if spec.group_splits:
            details.append("groups")
        if spec.relabel:
            details.append(f"vertex ids at random (seed {spec.relabel})")
        for axis, planes in spec.planes:
            details.append(
                f"planes along {axis} at {', '.join(f'{p:g}' for p in planes)}"
            )
        if spec.rotation:
            details.append(
                "rotated "
                + ", ".join(
                    f"{degrees:g} deg about {axis}" for axis, degrees in spec.rotation
                )
            )
        print(f"{name:24s} {', '.join(details)}")
    return 0


def _command_generate(args):
    if args.name not in PRESETS:
        print(
            f"unknown mesh {args.name!r}; known: {', '.join(PRESETS)}", file=sys.stderr
        )
        return 2
    spec = _apply_overrides(PRESETS[args.name], args)
    mesh = build(spec)
    path = write(mesh, args.output)
    if args.xdmf:
        write_xdmf(mesh, path, path.with_suffix(".xdmf"))
    info = manifest(mesh, path)
    if args.manifest:
        Path(args.manifest).write_text(json.dumps(info, indent=2) + "\n", "utf-8")
    if args.check:
        report = validate_file(path, label=f"{spec.name} -> {path}")
        report.show()
        if not report.ok():
            return 1
    print(f"{path} ({info['cells']} cells, mesh-id {info['mesh-id']})")
    return 0


def _command_check(args):
    failed = False
    for path in args.files:
        report = validate_file(path, boundary_format=args.boundary_format)
        report.show()
        failed |= not report.ok()
    return 1 if failed else 0


def _command_self_test(args):
    failed = False
    with tempfile.TemporaryDirectory() as directory:
        for name, spec in PRESETS.items():
            reference = None
            for boundary_format in sorted(BOUNDARY_FORMATS):
                variant = replace(spec, boundary_format=boundary_format)
                mesh = build(variant)
                path = write(mesh, Path(directory) / f"{name}-{boundary_format}.h5")
                report = validate_file(path, label=f"{name} [{boundary_format}]")
                # the packing must not change what the mesh means
                decoded = decode_boundary(
                    encode_boundary(mesh.tags, boundary_format), boundary_format
                )
                report.require(
                    bool(np.array_equal(decoded, mesh.tags)),
                    "boundary packing does not survive a round trip",
                )
                if reference is None:
                    reference = manifest(mesh, path)["mesh-id"]
                report.show()
                failed |= not report.ok()
            # rebuilding has to give the same bytes, or snapshots are worthless
            rebuilt = manifest(build(spec), "x")["mesh-id"]
            if rebuilt != reference:
                print(f"[FAILED] {name}: not reproducible", file=sys.stderr)
                failed = True
    # the relabelled meshes are there to reach the faces that the others do
    # not, as many pairs of sides as RELABELLED_PAIRS states
    for base, wanted in RELABELLED_PAIRS.items():
        name = f"{base}-relabel"
        pairs = set(rupture_sides_of(build(PRESETS[name])))
        if len(pairs) < wanted:
            print(
                f"[FAILED] {name}: its rupture faces hold {len(pairs)} pairs of "
                f"sides, {sorted(pairs)}, not the {wanted} of its seed",
                file=sys.stderr,
            )
            failed = True
        else:
            print(f"[ok] {name}: rupture faces on {len(pairs)} pairs of sides")
    return 1 if failed else 0


def _quadratic_map(corners, nodes, local):
    """The map of a cell of the second order at the reference coordinates
    `local` and its Jacobian: the vertices `corners` and the nodes `nodes` in
    the middle of its edges, in the order of gmsh (GMSH_EDGES)."""
    weights = np.array([1.0 - local.sum(), local[0], local[1], local[2]])
    # the derivatives of the barycentric coordinates along the reference axes
    gradients = np.array([[-1.0, -1.0, -1.0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
    point = np.zeros(3)
    jacobian = np.zeros((3, 3))
    for vertex in range(4):
        w = weights[vertex]
        point += w * (2.0 * w - 1.0) * corners[vertex]
        jacobian += np.outer(corners[vertex], (4.0 * w - 1.0) * gradients[vertex])
    for edge, (a, b) in enumerate(GMSH_EDGES):
        point += 4.0 * weights[a] * weights[b] * nodes[edge]
        jacobian += np.outer(
            nodes[edge], 4.0 * (weights[a] * gradients[b] + weights[b] * gradients[a])
        )
    return point, jacobian


def locate(coords, connect, point, nodes=None):
    """Return the smallest barycentric coordinate of a point in its cell.

    The value is negative if no cell contains the point, zero if it lies on a
    face, an edge or a vertex, and positive if it is strictly interior. Where a
    cell is of the second order (`nodes`, its nodes beyond the vertices as
    Mesh.nodes has them), the coordinates are those of its curved map, found by
    Newton's method from the ones of the straight-sided cell.
    """
    best = -np.inf
    target = np.asarray(point, dtype=np.float64)
    for index, cell in enumerate(connect):
        x = coords[cell]
        frame = np.column_stack([x[1] - x[0], x[2] - x[0], x[3] - x[0]])
        local = np.linalg.solve(frame, target - x[0])
        if nodes is not None:
            for _ in range(50):
                mapped, jacobian = _quadratic_map(x, nodes[index], local)
                step = np.linalg.solve(jacobian, target - mapped)
                local = local + step
                if np.max(np.abs(step)) < 1e-13:
                    break
        smallest = min(1.0 - local.sum(), *local)
        best = max(best, smallest)
    return best


def locate_on_fault(coords, connect, tags, point, tolerance=1e-9):
    """Return the smallest barycentric coordinate of a point on the fault.

    Only faces tagged as dynamic rupture are considered, and only those whose
    plane contains the point. The value is negative if no such face contains
    it, zero if it lies on an edge or a vertex of the fault triangulation.
    """
    point = np.asarray(point, dtype=np.float64)
    best = -np.inf
    rupture = FACE_TYPES["dynamic-rupture"]
    for cell, slot in zip(*np.nonzero(tags == rupture)):
        a, b, c = coords[connect[cell, list(FACE_VERTICES[slot])]]
        normal = np.cross(b - a, c - a)
        area = np.linalg.norm(normal)
        scale = max(np.linalg.norm(b - a), np.linalg.norm(c - a))
        if abs(np.dot(point - a, normal)) / area > tolerance * scale:
            continue
        # barycentric coordinates from signed sub-areas
        weights = [
            np.dot(np.cross(c - b, point - b), normal),
            np.dot(np.cross(a - c, point - c), normal),
            np.dot(np.cross(b - a, point - a), normal),
        ]
        best = max(best, min(weights) / area**2)
    return best


def _command_locate(args):
    """Check that every receiver is strictly inside a cell of every mesh.

    A point on a face, an edge or a vertex has no well-defined cell; which one
    it is assigned to can depend on the decomposition, and since a DG
    solution is discontinuous across faces, the same run then reports
    different values on different rank counts. On these meshes that is easy
    to hit: every cube diagonal is an edge shared by all six tetrahedra.
    """
    import h5py

    points = []
    for line in Path(args.receivers).read_text(encoding="utf-8").splitlines():
        if line.strip():
            points.append([float(value) for value in line.split()])
    failed = False
    for path in args.files:
        nodes = None
        with h5py.File(path, "r") as handle:
            coords = handle["geometry"][:]
            connect = handle["connect"][:].astype(np.int64)
            if args.fault:
                boundary_format, _, _ = infer_formats(handle)
                tags = decode_boundary(handle["boundary"][:], boundary_format)
            if "geometry_ho" in handle:
                # cells of the second order, as Spec.curve writes them
                nodes = handle["geometry_ho"][:].reshape(connect.shape[0], -1, 3)
                if nodes.shape[1] != len(GMSH_EDGES):
                    raise SystemExit(f"{path}: cells of an order other than two")
        if args.fault:
            margins = [locate_on_fault(coords, connect, tags, p) for p in points]
        else:
            margins = [locate(coords, connect, point, nodes) for point in points]
        worst = min(margins)
        ok = worst >= args.margin
        failed |= not ok
        status = "ok" if ok else "FAILED"
        print(
            f"[{status}] {Path(path).name}: smallest barycentric coordinate "
            + ", ".join(f"{margin:.4f}" for margin in margins)
        )
    return 1 if failed else 0


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="generate the small PUML meshes used for verification"
    )
    commands = parser.add_subparsers(dest="command", required=True)

    generate = commands.add_parser("generate", help="write a mesh")
    generate.add_argument("name")
    generate.add_argument("-o", "--output", required=True)
    generate.add_argument("--manifest", help="write a JSON description next to it")
    generate.add_argument("--xdmf", action="store_true", help="also write an XDMF")
    generate.add_argument(
        "--no-check",
        dest="check",
        action="store_false",
        help="skip validation of the result",
    )
    generate.set_defaults(check=True, func=_command_generate)
    _add_override_arguments(generate)

    check = commands.add_parser("check", help="validate existing meshes")
    check.add_argument("files", nargs="+")
    check.add_argument(
        "--boundary-format",
        choices=sorted(BOUNDARY_FORMATS),
        help="override the format instead of inferring it, for older meshes "
        "that carry no attributes",
    )
    check.set_defaults(func=_command_check)

    listing = commands.add_parser("list", help="show the known meshes")
    listing.set_defaults(func=_command_list)

    locate_parser = commands.add_parser(
        "locate", help="check that receivers lie strictly inside a cell"
    )
    locate_parser.add_argument("receivers")
    locate_parser.add_argument("files", nargs="+")
    locate_parser.add_argument(
        "--fault",
        action="store_true",
        help="the points are on-fault receivers; locate them on the rupture faces",
    )
    locate_parser.add_argument(
        "--margin",
        type=float,
        default=0.01,
        help="required distance from the cell boundary, in barycentric units",
    )
    locate_parser.set_defaults(func=_command_locate)

    self_test = commands.add_parser("self-test", help="build and validate all meshes")
    self_test.set_defaults(func=_command_self_test)

    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
