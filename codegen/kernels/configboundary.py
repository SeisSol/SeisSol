# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""The kernels for the faces between cells of different configurations.

The configurations whose materials pose the Riemann problem in the same
quantities, and that fuse the same number of simulations, form a family (cf.
model::SameFamily). An anisotropic solid poses its Riemann problem in a material
of its own, but in the quantities of an elastic one: it is of the family of the
isotropic solids. The cells of two configurations can be face neighbors if they
fuse the same number of simulations. The corrector of a face reads what the
neighbor wrote on it: the trace of its time integral on the face, in the face
basis of its configuration (see the face traces in aderdg.py). The trace of a
neighbor of another configuration of the family is converted in two steps, each
one generated for a single configuration:

- toCanonical: from the configuration into the canonical form of its family:
  the face basis of the largest order of the family in the build, the
  quantities of the Riemann problem, and double precision if a configuration of
  the build computes in double precision, single precision otherwise. The modal
  basis is hierarchical, so a lower order is padded with zeros. A configuration
  in single precision pads and selects in single precision and widens last:
  both only copy values, which is exact in any precision, and products in
  double precision run at a fraction of the rate on many GPUs.
- fromCanonical: from the canonical form into the configuration. For a
  configuration of a lower order than the canonical one, the trace is projected
  to the face basis of the configuration, which in an orthogonal hierarchical
  basis keeps its first modes. The quantities outside the canonical form, i.e.
  memory variables, are zero. For a configuration in single precision and a
  canonical form in double precision, the canonical form is narrowed first, and
  selected in single precision: TensorForge computes a kernel in the precision
  of its result, intermediate results included.

Each side of a face writes its traces in its own parametrisation of the face,
and the corrector reads the neighbor's trace through the reflection R between
the two (see the face traces in aderdg.py). The conversion commutes with R: R
keeps the degree of a mode, and the L2 projection between two orders commutes
with a symmetry of the face. So the conversion needs no side, and fromCanonical
hands the corrector a trace in the neighbor's parametrisation, which it reads
through R as any. Hence the number of kernels grows linearly with the number of
configurations, and the kernels of a configuration only depend on the
canonical form of its family.

The families (FAMILIES: the solids, the fluids and the poroelastic solids) pose
the Riemann problem in different quantities, but the cells of any two of them
can be face neighbors as well: their families are coupled. A cell of the one
converts the trace of a neighbor of the other from the canonical form of the
family of the neighbor:

- fromCoupledCanonical(family): as fromCanonical, from the canonical form of the
  coupled family with the index `family`, with the quantities mapped across by
  the matrix of the face (the runtime tensor coupling(family)): the
  contribution of the neighbor to the Godunov state at the face, in the
  quantities of the cell, which the code sets up from the impedances of both
  sides (model::coupledNeighborMap). The corrector applies the flux of the cell
  alone to it, apart from the jump of the two traces (see
  kernels::applyFaceCorrectors), as the cell's own trace: so this conversion
  reflects it into the cell's parametrisation of the face itself. If the order
  of the configuration is the larger one, the basis is padded instead of
  projected. As in fromCanonical, a configuration in single precision narrows
  first.

For that, toCanonical exists for the configurations of a family that another
family in the build is coupled to, too.

A damaged solid (equations/damage.py) is a family of its own, coupled to the
others; two damaged configurations convert into neither. Its cells hand their
neighbors what they transport (see NonLinearCK), and the canonical form of its
family is the part of it that the Riemann problem of a solid reads: the stress
the cell evaluates and its velocity, laid out as for an elastic solid. That
stress is the total one, the background of the initial strain included, while
the cells of the other families carry the perturbation of a background: a face
between the two takes the neighbor to carry the undamaged background stress
sigma0 of the damaged cell (model::DamageMaterial::backgroundStress), which the
conversions take off and put back. As the traces are time integrals, it enters
them times the interval of the cell that reads them (the scalar `interval`), on
the constant function of the face basis (faceOne):

- a cell of another family converts the trace of a damaged neighbor with
  fromCoupledCanonical(damage), as from any coupled family, with a coupling
  matrix of one row more: the contribution of -sigma0 to the Godunov state;
- a damaged cell converts the trace of a neighbor of another family with
  fromCoupledCanonical(family) into what it transports itself: the stress
  tensor (a fluid's pressure as an isotropic one) plus sigma0 (per face,
  coupling(family)), and the velocity. Nothing else, which its corrector does
  not read at such a face, and no bounds of wave speeds, so that it scales the
  flux there with its own. Its corrector reads the converted trace as the one
  of a neighbor of its own configuration, through R, so this conversion is not
  reflected; the Godunov flux between the two materials is in the matrices of
  the face that the corrector scales (cf. SolverSetup::assembleCoupledFaceFlux
  of NonLinearCK).

A companion whose faces carry their flux as scalars at their points (a material
that varies inside a cell, a curved cell: aderdg.nodalFaceFlux) has no operator
of the side of the neighbor that a contribution to the Godunov state could be
applied with. It converts the trace of a neighbor of another family into its
own quantities instead, as the trace of a neighbor of its own configuration,
which its corrector reads through R as any (so the conversion is not
reflected), and takes the Godunov state of the face from the materials of both
sides at the points of the face, the neighbor's an isotropic one of the medium
of the companion with the impedances of the neighbor (see
model::equivalentFaceMaterial):

- fromCoupledCanonical(family), into the trace: as fromCanonical, from the
  canonical form of the coupled family `family`, with the quantities mapped
  across by the matrix of the face (coupling(family)): a fluid's pressure into
  the normal stresses of a solid, the normal traction of a solid into the
  pressure of a fluid, the velocity into the velocity; from a damaged
  neighbor, with one row more, as for any cell of another family: its
  background stress, -sigma0 in the quantities of the cell.
"""

import os
from typing import Dict, NamedTuple, Optional

import numpy as np
from kernels.common import generate_kernel_name_prefix
from kernels.multsim import OptionalDimTensor
from kernels.output import write_if_changed
from kernels.quantities import (
    FaceRole,
    QuantityGroup,
    QuantityKind,
    layout,
    total_extent,
)
from yateto import Scalar, Tensor, parameterSpaceFromRanges
from yateto.functions import cast
from yateto.memory import CSCMemoryLayout
from yateto.type import Datatype

#: The material whose quantities the Riemann problem of each equation has (cf.
#: RiemannQuantitiesOf in the C++ material models): an anisotropic solid has
#: those of an elastic one.
RIEMANN_MATERIAL = {
    "elastic": "elastic",
    "viscoelastic": "elastic",
    "acoustic": "acoustic",
    "viscoacoustic": "acoustic",
    "anisotropic": "elastic",
    "poroelastic": "poroelastic",
    # a damaged solid hands its neighbours what it transports (its strain, its
    # velocity and the stress it evaluates), not the quantities of an elastic
    # Riemann problem: a family of its own (see the top of this file)
    "damage": "damage",
}

#: The damaged solids, a family of their own (see the top of this file).
DAMAGE = "damage"

#: The families, by the materials whose quantities their Riemann problems have:
#: the solids, the fluids, the poroelastic solids and the damaged solids. The
#: index of a family is its position here, as model::familyIndex has it. The
#: cells of any two families can be face neighbors: their families are coupled.
FAMILIES = ("elastic", "acoustic", "poroelastic", DAMAGE)

#: The families whose configurations convert into each other: all but the
#: damaged solids, whose configurations convert into none (see plans).
CONVERTING_FAMILIES = ("elastic", "acoustic", "poroelastic")

#: The quantities of the Riemann problem of each family, as its equations lay
#: them out.
RIEMANN_GROUPS = {
    "elastic": (
        QuantityGroup("s", QuantityKind.SYM_TENSOR2, FaceRole.TRACTION),
        QuantityGroup("v", QuantityKind.VECTOR, FaceRole.VELOCITY),
    ),
    "acoustic": (
        QuantityGroup("pprime", QuantityKind.SCALAR, FaceRole.TRACTION),
        QuantityGroup("v", QuantityKind.VECTOR, FaceRole.VELOCITY),
    ),
    "poroelastic": (
        QuantityGroup("s", QuantityKind.SYM_TENSOR2, FaceRole.TRACTION),
        QuantityGroup("v", QuantityKind.VECTOR, FaceRole.VELOCITY),
        QuantityGroup("p", QuantityKind.SCALAR, FaceRole.EXTRA_TRACTION),
        QuantityGroup("vf", QuantityKind.VECTOR, FaceRole.EXTRA_VELOCITY),
    ),
    # of what a damaged solid transports, what the Riemann problem of a solid
    # reads: the stress it evaluates and its velocity
    DAMAGE: (
        QuantityGroup("s", QuantityKind.SYM_TENSOR2, FaceRole.TRACTION),
        QuantityGroup("v", QuantityKind.VECTOR, FaceRole.VELOCITY),
    ),
}


def family(args):
    """What the configurations whose cells can be face neighbors share."""
    return (RIEMANN_MATERIAL[args.equations], args.multipleSimulations)


class Plan(NamedTuple):
    """The kernels of a configuration for its faces towards others."""

    #: the order of the canonical form of the family, which toCanonical
    #: converts to; None if toCanonical is not generated
    canonical_order: Optional[int]
    #: whether the canonical forms are in double precision: if a configuration
    #: of the build computes in double precision (the same for all families, so
    #: that the C++ side has one type for them)
    canonical_double: bool
    #: whether fromCanonical, from the canonical form of the family, is
    #: generated
    from_family: bool
    #: per coupled family with a configuration in the build, by its name: the
    #: order of its canonical form, which fromCoupledCanonical converts from
    coupled: Dict[str, int]


def is_double(args):
    """Whether the configuration of `args` computes in double precision."""
    return args.precision in ["d", "f64"]


def plans(config_args):
    """Per configuration: its Plan. The canonical form of a family has the
    largest order of the family in the build, and double precision if any
    configuration of the build has it. toCanonical and fromCanonical exist for
    the configurations of a family of CONVERTING_FAMILIES with more than one
    configuration in the build; toCanonical and fromCoupledCanonical for those
    of a family that another family in the build is coupled to, for each of
    them."""
    canonical_double = any(is_double(args) for args in config_args)
    orders = {}
    counts = {}
    for args in config_args:
        key = family(args)
        orders[key] = max(orders.get(key, 0), args.order)
        # a companion of a configuration (a material that varies inside a cell, curved cells)
        # writes its traces as the configuration does, and a cell reads them as they are
        # (kernels::traceCompatible): only the configurations themselves count
        if not (
            getattr(args, "material_nodal", False)
            or getattr(args, "curvilinear", False)
        ):
            counts[key] = counts.get(key, 0) + 1

    result = []
    for args in config_args:
        material, simulations = family(args)
        coupled = {
            other: orders[(other, simulations)]
            for other in FAMILIES
            if other != material and (other, simulations) in orders
        }
        # what a damaged solid hands its neighbors besides its stress and its
        # velocity (the bounds of its waves among it) is in no canonical form:
        # its configurations do not convert into each other (cf.
        # kernels::Convertible)
        with_family = (
            material in CONVERTING_FAMILIES
            and counts.get((material, simulations), 0) > 1
        )
        result.append(
            Plan(
                canonical_order=(
                    orders[(material, simulations)] if with_family or coupled else None
                ),
                canonical_double=canonical_double,
                from_family=with_family,
                coupled=coupled,
            )
        )
    return result


def num_bases(order):
    return order * (order + 1) * (order + 2) // 6


def num_face_bases(order):
    return order * (order + 1) // 2


def _dense(tensor):
    matrix = np.zeros(tensor.shape())
    for index, value in tensor.values().items():
        matrix[index] = float(value)
    return matrix


def canonical_quantities(aderdg, material=None):
    """The quantities of the canonical form of the family of `material`: for a
    damaged solid, the ones of RIEMANN_GROUPS; for the others, the quantities
    of the Riemann problem, the primary ones, which every configuration of a
    family has first, in the same order."""
    if material == DAMAGE:
        return total_extent(layout(RIEMANN_GROUPS[DAMAGE]))
    return total_extent(layout(aderdg.primaryGroups()))


def _fused(integral, name, shape, datatype, **kwargs):
    """A tensor with the fused simulations of `integral`, of `datatype`."""
    return OptionalDimTensor(
        name,
        integral.optName(),
        integral.optSize(),
        integral.optPos(),
        shape,
        datatype=datatype,
        **kwargs,
    )


def _face_one(aderdg):
    """The coefficients of the constant function one in the face basis of the
    configuration of `aderdg`: in a hierarchical orthogonal basis, the first
    function alone, which is the constant one (its square integrates to its
    value squared times the area of the reference triangle, a half); in the
    Bernstein basis, all functions alike, as they sum up to one."""
    modes = aderdg.num2DBasisFunctions()
    if aderdg.basis.hierarchical and aderdg.basis.orthogonal:
        mass = _dense(aderdg.db.M2)
        one = np.zeros(modes)
        one[0] = 1.0 / np.sqrt(2.0 * mass[0, 0])
        return one
    if aderdg.basis.name == "bernstein":
        return np.ones(modes)
    raise ValueError(
        f"no coefficients of a constant function in the {aderdg.basis.name} basis"
    )


def _fused_constant(integral, name, values, datatype):
    """The constant `values` as a tensor with the fused simulations of
    `integral`, the same for each simulation."""
    shape = values.shape
    if integral.optSize() > 1:
        position = integral.optPos()
        values = np.repeat(
            np.expand_dims(values, axis=position), integral.optSize(), axis=position
        )
    return _fused(integral, name, shape, datatype, spp=values)


def add_kernels(generator, aderdg, matrices_dir, plan, material, precision, targets):
    """Adds the kernels that `plan` names (see Plan) of the configuration of
    `aderdg`, whose equations pose the Riemann problem in `material`, for
    `targets`."""
    if plan.canonical_order is not None:
        if material == DAMAGE:
            _add_damage_canonical(
                generator,
                aderdg,
                plan.canonical_order,
                canonical_type(plan),
                precision,
                targets,
            )
        else:
            _add_family_kernels(
                generator,
                aderdg,
                matrices_dir,
                plan.canonical_order,
                plan.from_family,
                canonical_type(plan),
                precision,
                targets,
            )
    if plan.coupled:
        if material == DAMAGE:
            _add_damage_coupled_kernels(
                generator,
                aderdg,
                plan.coupled,
                canonical_type(plan),
                precision,
                targets,
            )
        elif into_trace(aderdg, material):
            _add_trace_coupled_kernels(
                generator,
                aderdg,
                plan.coupled,
                canonical_type(plan),
                precision,
                targets,
            )
        else:
            _add_coupled_kernels(
                generator,
                aderdg,
                matrices_dir,
                plan.coupled,
                material,
                canonical_type(plan),
                precision,
                targets,
            )


def into_trace(aderdg, material):
    """Whether the configuration of `aderdg`, whose equations pose the Riemann
    problem in `material`, converts the trace of a neighbor of another family
    into a trace of its own quantities, which its corrector reads as the trace
    of a neighbor of its own configuration (see the top of this file), rather
    than into the contribution of the neighbor to the Godunov state: a damaged
    solid, and a companion whose faces carry their flux at their points."""
    return material == DAMAGE or getattr(aderdg, "nodalFaceFlux", False)


def canonical_type(plan):
    """The datatype of the canonical forms (see Plan)."""
    return Datatype.F64 if plan.canonical_double else Datatype.F32


def _face_degree(modes):
    """The degree of the face basis of `modes` functions."""
    degree = 0
    while num_face_bases(degree + 1) < modes:
        degree += 1
    assert num_face_bases(degree + 1) == modes, f"no face basis has {modes} functions"
    return degree


def _bernstein_indices(degree):
    """The multi-indices (a_0, a_1, a_2) of the Bernstein polynomials of a face
    of `degree`, in the order of the basis (see the basis.json of its
    matrices): by a_1 + a_2, and within the same sum a_2 slowest and a_1
    fastest, a_0 = degree - a_1 - a_2 at the vertex at the origin."""
    indices = []
    for grade in range(degree + 1):
        for a2 in range(grade + 1):
            a1 = grade - a2
            indices.append((degree - a1 - a2, a1, a2))
    return indices


def _bernstein_face_mass(rowDegree, columnDegree):
    """The integrals of the products of the Bernstein polynomials of a face of
    the degrees `rowDegree` and `columnDegree` over the reference triangle: a
    product of two of them is a multiple of one of the summed degree, whose
    integral is the area of the triangle times 2 / ((k + 1) (k + 2))."""
    from math import factorial

    def multinomial(index):
        result = factorial(sum(index))
        for part in index:
            result //= factorial(part)
        return result

    total = rowDegree + columnDegree
    rows = _bernstein_indices(rowDegree)
    columns = _bernstein_indices(columnDegree)
    mass = np.zeros((len(rows), len(columns)))
    for i, alpha in enumerate(rows):
        for j, beta in enumerate(columns):
            gamma = tuple(a + b for a, b in zip(alpha, beta))
            mass[i, j] = (
                multinomial(alpha)
                * multinomial(beta)
                / multinomial(gamma)
                / ((total + 1) * (total + 2))
            )
    return mass


def _face_mass(aderdg, rowDegree, columnDegree):
    """The integrals of the products of the face basis functions of two degrees,
    for a basis that is not hierarchical and orthogonal, checked against the
    mass matrix of the face of the configuration where the degrees are its
    own."""
    if aderdg.basis.name != "bernstein":
        raise ValueError(
            f"configurations of different orders meet in the {aderdg.basis.name} basis "
            "only where it is hierarchical and orthogonal"
        )
    own = aderdg.order - 1
    expected = _dense(aderdg.db.M2)
    if aderdg.transpose(aderdg.db.M2.name()):
        expected = expected.T
    computed = _bernstein_face_mass(own, own)
    if not np.allclose(computed, expected, rtol=1e-12, atol=1e-14):
        raise RuntimeError(
            "the Bernstein polynomials of a face are not numbered as their matrices are"
        )
    return _bernstein_face_mass(rowDegree, columnDegree)


def _change_of_order(aderdg, rows, columns, name, real):
    """The face basis of `columns` modes into the one of `rows` modes: the L2
    projection, which keeps a smaller face basis as it is and projects a
    larger one. In an orthogonal hierarchical basis that is the identity on the
    modes both have, which pads and selects; in another (Bernstein), it is
    M_rr^-1 M_rc with the integrals of the products of the two face bases."""
    if rows == columns or (aderdg.basis.hierarchical and aderdg.basis.orthogonal):
        matrix = np.eye(rows, columns)
    else:
        rowDegree = _face_degree(rows)
        columnDegree = _face_degree(columns)
        matrix = np.linalg.solve(
            _face_mass(aderdg, rowDegree, rowDegree),
            _face_mass(aderdg, rowDegree, columnDegree),
        )
        matrix[np.abs(matrix) < 1e-14 * np.abs(matrix).max()] = 0.0
    return Tensor(
        name,
        (rows, columns),
        matrix,
        CSCMemoryLayout,
        datatype=real,
    )


def _add_family_kernels(
    generator,
    aderdg,
    matrices_dir,
    canonical_order,
    from_family,
    wide,
    precision,
    targets,
):
    """Adds toCanonical and, if `from_family`, fromCanonical, with the
    canonical form of datatype `wide`."""
    real = Datatype.F64 if precision == "double" else Datatype.F32
    assert real == wide or wide == Datatype.F64

    trace = aderdg.faceTrace
    converted = aderdg.faceTraceNeighbor
    modes = aderdg.num2DBasisFunctions()
    quantities = aderdg.numQuantities()
    canonical_modes = num_face_bases(canonical_order)
    canonical_count = canonical_quantities(aderdg)
    assert modes <= canonical_modes and canonical_count <= quantities

    def fused(name, shape, **kwargs):
        return _fused(trace, name, shape, **kwargs)

    # unpadded, so that all configurations of a family lay it out alike
    canonical = fused(
        "canonicalTrace", (canonical_modes, canonical_count), datatype=wide
    )

    padded = modes < canonical_modes
    selected = canonical_count < quantities

    # in the precision of the configuration, as toCanonical and fromCanonical
    # compute
    embed = _change_of_order(aderdg, canonical_modes, modes, "canonicalEmbed", real)
    project = _change_of_order(aderdg, modes, canonical_modes, "canonicalProject", real)
    select = np.eye(quantities, canonical_count)
    selectTo = Tensor(
        "canonicalSelect", select.shape, select, CSCMemoryLayout, datatype=real
    )
    selectFrom = Tensor(
        "canonicalSelectT", select.T.shape, select.T, CSCMemoryLayout, datatype=real
    )

    for target in targets:
        prefix = generate_kernel_name_prefix(target)

        # to the canonical form: pad and select first, then widen
        if not padded and not selected:
            source = trace["kq"]
            toCanonical = canonical["kq"] <= (
                cast(source, wide) if real != wide else source
            )
        else:
            if padded and selected:
                product = embed["kl"] * trace["lp"] * selectTo["pq"]
            elif padded:
                product = embed["kl"] * trace["lq"]
            else:
                product = trace["kp"] * selectTo["pq"]
            if real != wide:
                narrow = fused(
                    f"{prefix}narrowCanonicalTrace",
                    (canonical_modes, canonical_count),
                    datatype=real,
                    temporary=True,
                )
                toCanonical = [
                    narrow["kq"] <= product,
                    canonical["kq"] <= cast(narrow["kq"], wide),
                ]
            else:
                toCanonical = canonical["kq"] <= product
        generator.add(f"{prefix}toCanonical", toCanonical, target=target)

        # from the canonical form: narrow first, then project and select
        if not from_family:
            continue
        if not padded and not selected:
            source = canonical["kp"]
            fromCanonical = converted["kp"] <= (
                cast(source, real) if real != wide else source
            )
        else:
            if real != wide:
                narrow = fused(
                    f"{prefix}narrowCanonicalTrace",
                    (canonical_modes, canonical_count),
                    datatype=real,
                    temporary=True,
                )
                narrowing = [narrow["lq"] <= cast(canonical["lq"], real)]
            else:
                narrow = canonical
                narrowing = []
            if padded and selected:
                product = project["kl"] * narrow["lq"] * selectFrom["qp"]
            elif padded:
                product = project["kl"] * narrow["lp"]
            else:
                product = narrow["kq"] * selectFrom["qp"]
            fromCanonical = narrowing + [converted["kp"] <= product]
        generator.add(f"{prefix}fromCanonical", fromCanonical, target=target)


def _add_coupled_kernels(
    generator, aderdg, matrices_dir, coupled, material, wide, precision, targets
):
    """Adds the family fromCoupledCanonical, over the index of the coupled family
    of the neighbor (see FAMILIES), for the coupled families in `coupled` (see
    Plan), whose canonical forms are of datatype `wide`. Its tensors are groups
    over the index of the coupled family."""
    real = Datatype.F64 if precision == "double" else Datatype.F32
    assert real == wide or wide == Datatype.F64

    trace = aderdg.faceTrace
    converted = aderdg.faceTraceNeighbor
    modes = aderdg.num2DBasisFunctions()
    quantities = aderdg.numQuantities()

    assert tuple(aderdg.primaryGroups()) == RIEMANN_GROUPS[material]

    shape = {}
    canonical = {}
    coupling = {}
    change = {}
    for name, coupled_order in coupled.items():
        index = FAMILIES.index(name)
        coupled_count = total_extent(layout(RIEMANN_GROUPS[name]))
        coupled_modes = num_face_bases(coupled_order)

        shape[index] = (coupled_modes, coupled_count)
        canonical[index] = _fused(
            trace, f"coupledCanonicalTrace({index})", shape[index], datatype=wide
        )

        # per face: the quantities of the neighbor into the contribution of the
        # neighbor to the Godunov state, in the quantities of the cell and in the
        # precision of the configuration; from a damaged solid, with one row
        # more, the contribution of the background stress it does not carry
        # (see the top of this file)
        rows = coupled_count + 1 if name == DAMAGE else coupled_count
        coupling[index] = Tensor(
            f"coupling({index})", (rows, quantities), datatype=real
        )

        # the face basis: projected from a larger order, padded from a smaller one
        change[index] = (
            _change_of_order(
                aderdg, modes, coupled_modes, f"coupledChangeOfOrder({index})", real
            )
            if coupled_modes != modes
            else None
        )

    # for the background stress of a damaged neighbor: the interval the traces
    # integrate over, the constant function on the face basis, and the row of
    # the coupling matrix that holds it
    if DAMAGE in coupled:
        interval = Scalar("interval")
        one = _fused_constant(trace, "faceOne", _face_one(aderdg), real)
        damaged = FAMILIES.index(DAMAGE)
        rows = coupling[damaged].shape()[0]
        backgroundRow = np.zeros((rows,))
        backgroundRow[rows - 1] = 1.0
        pickBackground = Tensor(
            "couplingBackgroundRow", (rows,), backgroundRow, datatype=real
        )

    for target in targets:
        prefix = generate_kernel_name_prefix(target)

        def fromCoupledCanonical(index):
            source = canonical[index]
            if real != wide:
                narrow = _fused(
                    trace,
                    f"{prefix}narrowCoupledCanonicalTrace({index})",
                    shape[index],
                    datatype=real,
                    temporary=True,
                )
                narrowing = [narrow["lq"] <= cast(source["lq"], real)]
            else:
                narrow = source
                narrowing = []

            # into the cell's parametrisation of the face, as the cell's own
            # trace (see applyFaceCorrectors)
            reflection = aderdg.traceReflection[aderdg.t("km")]
            count = shape[index][1]
            # the rows of the quantities of the neighbor (all but the one of the
            # background of a damaged solid)
            matrix = (
                coupling[index]["qp"].subslice("q", 0, count)
                if index == FAMILIES.index(DAMAGE)
                else coupling[index]["qp"]
            )
            if change[index] is None:
                product = reflection * narrow["mq"] * matrix
            else:
                product = reflection * change[index]["ml"] * narrow["lq"] * matrix
            if index == FAMILIES.index(DAMAGE):
                # the background stress of the damaged neighbor, which it carries
                # and the cell does not: constant on the face, so the reflection
                # keeps it
                product = (
                    product
                    + interval * one["k"] * pickBackground["q"] * coupling[index]["qp"]
                )
            return narrowing + [converted["kp"] <= product]

        generator.addFamily(
            f"{prefix}fromCoupledCanonical",
            parameterSpaceFromRanges(sorted(canonical)),
            fromCoupledCanonical,
            target=target,
        )


def _damage_selection(aderdg):
    """What of the transported quantities of a damaged solid (rows) the
    canonical form of its family has (columns, as RIEMANN_GROUPS lays them out):
    the stress it evaluates and its velocity."""
    transported = {FaceRole.TRACTION: "sigma", FaceRole.VELOCITY: "v"}
    columns = []
    for group in RIEMANN_GROUPS[DAMAGE]:
        start, stop = aderdg.transportGroupSlice(transported[group.role])
        assert stop - start == group.extent
        columns += range(start, stop)
    select = np.zeros((aderdg.numTransportQuantities(), len(columns)))
    for canonical, column in enumerate(columns):
        select[column, canonical] = 1.0
    return select


def _damage_transport_map(aderdg, name):
    """The canonical form of the coupled family `name` (rows) into what a
    damaged solid transports (columns): the traction of its Riemann problem
    into the stress tensor, a fluid's pressure as an isotropic one, and the
    velocity into the velocity. Nothing else: the corrector of a damaged cell
    reads nothing else at such a face, and the bounds of the wave speeds stay
    zero, so that it scales the flux with its own."""
    stress = aderdg.transportGroupSlice("sigma")[0]
    velocity = aderdg.transportGroupSlice("v")[0]
    blocks = layout(RIEMANN_GROUPS[name])
    matrix = np.zeros((total_extent(blocks), aderdg.numTransportQuantities()))
    for block in blocks:
        group = block.group
        if group.role is FaceRole.TRACTION:
            if group.kind is QuantityKind.SYM_TENSOR2:
                for component in range(block.extent):
                    matrix[block.offset + component, stress + component] = 1.0
            else:
                # the pressure of a fluid, its mean normal stress: the diagonal
                # (in Voigt order) of an isotropic stress
                assert group.kind is QuantityKind.SCALAR
                for component in range(3):
                    matrix[block.offset, stress + component] = 1.0
        elif group.role is FaceRole.VELOCITY:
            for component in range(block.extent):
                matrix[block.offset + component, velocity + component] = 1.0
        # the pore pressure and the filtration of a poroelastic solid stay
        # behind: a damaged solid has no pores, the face is sealed
    return matrix


def _add_damage_canonical(generator, aderdg, canonical_order, wide, precision, targets):
    """Adds toCanonical of a damaged solid, into the canonical form of its
    family (see the top of this file) of datatype `wide`: as for the other
    families, with the stress and the velocity selected from what it
    transports."""
    real = Datatype.F64 if precision == "double" else Datatype.F32
    assert real == wide or wide == Datatype.F64

    trace = aderdg.faceTrace
    modes = aderdg.num2DBasisFunctions()
    canonical_modes = num_face_bases(canonical_order)
    select = _damage_selection(aderdg)
    count = select.shape[1]
    assert modes <= canonical_modes

    canonical = _fused(trace, "canonicalTrace", (canonical_modes, count), datatype=wide)
    padded = modes < canonical_modes
    embed = _change_of_order(aderdg, canonical_modes, modes, "canonicalEmbed", real)
    selectTo = Tensor(
        "canonicalSelect", select.shape, select, CSCMemoryLayout, datatype=real
    )

    for target in targets:
        prefix = generate_kernel_name_prefix(target)
        # pad and select first, then widen
        if padded:
            product = embed["kl"] * trace["lp"] * selectTo["pq"]
        else:
            product = trace["kp"] * selectTo["pq"]
        if real != wide:
            narrow = _fused(
                trace,
                f"{prefix}narrowCanonicalTrace",
                (canonical_modes, count),
                datatype=real,
                temporary=True,
            )
            toCanonical = [
                narrow["kq"] <= product,
                canonical["kq"] <= cast(narrow["kq"], wide),
            ]
        else:
            toCanonical = canonical["kq"] <= product
        generator.add(f"{prefix}toCanonical", toCanonical, target=target)


def _add_damage_coupled_kernels(generator, aderdg, coupled, wide, precision, targets):
    """Adds the family fromCoupledCanonical of a damaged solid, over the index
    of the coupled family of the neighbor (see FAMILIES), for the coupled
    families in `coupled` (see Plan), whose canonical forms are of datatype
    `wide`: into what the cell transports, with the background stress of the
    cell per face (coupling(family)), and not reflected (see the top of this
    file)."""
    real = Datatype.F64 if precision == "double" else Datatype.F32
    assert real == wide or wide == Datatype.F64

    trace = aderdg.faceTrace
    converted = aderdg.faceTraceNeighbor
    modes = aderdg.num2DBasisFunctions()
    transported = aderdg.numTransportQuantities()

    interval = Scalar("interval")
    one = _fused_constant(trace, "faceOne", _face_one(aderdg), real)

    shape = {}
    canonical = {}
    mapping = {}
    background = {}
    change = {}
    for name, coupled_order in coupled.items():
        index = FAMILIES.index(name)
        coupled_count = total_extent(layout(RIEMANN_GROUPS[name]))
        coupled_modes = num_face_bases(coupled_order)

        shape[index] = (coupled_modes, coupled_count)
        canonical[index] = _fused(
            trace, f"coupledCanonicalTrace({index})", shape[index], datatype=wide
        )
        matrix = _damage_transport_map(aderdg, name)
        mapping[index] = Tensor(
            f"coupledTransportMap({index})",
            matrix.shape,
            matrix,
            CSCMemoryLayout,
            datatype=real,
        )
        # per face: the background stress of the cell, in its stress columns
        background[index] = Tensor(f"coupling({index})", (transported,), datatype=real)
        change[index] = (
            _change_of_order(
                aderdg, modes, coupled_modes, f"coupledChangeOfOrder({index})", real
            )
            if coupled_modes != modes
            else None
        )

    for target in targets:
        prefix = generate_kernel_name_prefix(target)

        def fromCoupledCanonical(index):
            source = canonical[index]
            if real != wide:
                narrow = _fused(
                    trace,
                    f"{prefix}narrowCoupledCanonicalTrace({index})",
                    shape[index],
                    datatype=real,
                    temporary=True,
                )
                narrowing = [narrow["lq"] <= cast(source["lq"], real)]
            else:
                narrow = source
                narrowing = []

            if change[index] is None:
                product = narrow["kq"] * mapping[index]["qp"]
            else:
                product = change[index]["kl"] * narrow["lq"] * mapping[index]["qp"]
            return narrowing + [
                converted["kp"]
                <= product + interval * one["k"] * background[index]["p"]
            ]

        generator.addFamily(
            f"{prefix}fromCoupledCanonical",
            parameterSpaceFromRanges(sorted(canonical)),
            fromCoupledCanonical,
            target=target,
        )


def _add_trace_coupled_kernels(generator, aderdg, coupled, wide, precision, targets):
    """Adds the family fromCoupledCanonical into the trace (see the top of this
    file), over the index of the coupled family of the neighbor (see FAMILIES),
    for the coupled families in `coupled` (see Plan), whose canonical forms are
    of datatype `wide`: per face, the matrix coupling(family) maps the
    quantities of the canonical form into the quantities of the cell; from a
    damaged neighbor with one row more, the background stress it carries and
    the cell does not, as in _add_coupled_kernels."""
    real = Datatype.F64 if precision == "double" else Datatype.F32
    assert real == wide or wide == Datatype.F64

    trace = aderdg.faceTrace
    converted = aderdg.faceTraceNeighbor
    modes = aderdg.num2DBasisFunctions()
    quantities = aderdg.numQuantities()

    shape = {}
    canonical = {}
    coupling = {}
    change = {}
    for name, coupled_order in coupled.items():
        index = FAMILIES.index(name)
        coupled_count = total_extent(layout(RIEMANN_GROUPS[name]))
        coupled_modes = num_face_bases(coupled_order)

        shape[index] = (coupled_modes, coupled_count)
        canonical[index] = _fused(
            trace, f"coupledCanonicalTrace({index})", shape[index], datatype=wide
        )
        rows = coupled_count + 1 if name == DAMAGE else coupled_count
        coupling[index] = Tensor(
            f"coupling({index})", (rows, quantities), datatype=real
        )
        change[index] = (
            _change_of_order(
                aderdg, modes, coupled_modes, f"coupledChangeOfOrder({index})", real
            )
            if coupled_modes != modes
            else None
        )

    # for the background stress of a damaged neighbor, as in _add_coupled_kernels
    if DAMAGE in coupled:
        interval = Scalar("interval")
        one = _fused_constant(trace, "faceOne", _face_one(aderdg), real)
        damaged = FAMILIES.index(DAMAGE)
        rows = coupling[damaged].shape()[0]
        backgroundRow = np.zeros((rows,))
        backgroundRow[rows - 1] = 1.0
        pickBackground = Tensor(
            "couplingBackgroundRow", (rows,), backgroundRow, datatype=real
        )

    for target in targets:
        prefix = generate_kernel_name_prefix(target)

        def fromCoupledCanonical(index):
            source = canonical[index]
            if real != wide:
                narrow = _fused(
                    trace,
                    f"{prefix}narrowCoupledCanonicalTrace({index})",
                    shape[index],
                    datatype=real,
                    temporary=True,
                )
                narrowing = [narrow["lq"] <= cast(source["lq"], real)]
            else:
                narrow = source
                narrowing = []
            # in the parametrisation of the neighbor, as a trace of its own the
            # corrector reads through R
            count = shape[index][1]
            damaged = index == FAMILIES.index(DAMAGE)
            matrix = (
                coupling[index]["qp"].subslice("q", 0, count)
                if damaged
                else coupling[index]["qp"]
            )
            if change[index] is None:
                product = narrow["kq"] * matrix
            else:
                product = change[index]["kl"] * narrow["lq"] * matrix
            if damaged:
                # constant on the face, so that the reflection keeps it
                product = (
                    product
                    + interval * one["k"] * pickBackground["q"] * coupling[index]["qp"]
                )
            return narrowing + [converted["kp"] <= product]

        generator.addFamily(
            f"{prefix}fromCoupledCanonical",
            parameterSpaceFromRanges(sorted(canonical)),
            fromCoupledCanonical,
            target=target,
        )


def emit_header(aderdg, output_dir, key, plan, material, targets):
    """Tells the C++ side which kernels of the configuration `key`, whose
    equations pose the Riemann problem in `material`, exist, and for which
    canonical forms."""
    to_canonical = plan.canonical_order is not None
    count = canonical_quantities(aderdg, material) if to_canonical else 0
    families = len(FAMILIES)

    def boolean(value):
        return "true" if value else "false"

    def per_family(value):
        return "{" + ", ".join(value(name) for name in FAMILIES) + "}"

    def coupled_kernels(target):
        return per_family(
            lambda name: boolean(name in plan.coupled and target in targets)
        )

    coupled_orders = per_family(lambda name: str(plan.coupled.get(name, 0)))
    coupled_counts = per_family(
        lambda name: (
            str(total_extent(layout(RIEMANN_GROUPS[name])))
            if name in plan.coupled
            else "0"
        )
    )

    lines = [
        "// Generated by codegen/kernels/configboundary.py. Do not edit.",
        "",
        "#pragma once",
        "",
        '#include "Config.h"',
        "",
        "#include <array>",
        "#include <cstddef>",
        "",
        "namespace seissol::generated {",
        "",
        "template <typename Cfg>",
        "struct ConfigBoundaryKernels;",
        "",
        "/// Which kernels of the faces towards other configurations exist on the host and on the device,",
        "/// and the canonical forms they convert to and from: their order, their number of quantities",
        "/// and their precision.",
        "template <>",
        f"struct ConfigBoundaryKernels<{key}> {{",
        "  // toCanonical and fromCanonical, into and from the canonical form of the family",
        f"  static constexpr bool Host = {boolean(plan.from_family and 'cpu' in targets)};",
        f"  static constexpr bool Device = {boolean(plan.from_family and 'gpu' in targets)};",
        "  // toCanonical alone, which the configurations of the coupled families read as well",
        f"  static constexpr bool ToCanonicalHost = {boolean(to_canonical and 'cpu' in targets)};",
        f"  static constexpr bool ToCanonicalDevice = {boolean(to_canonical and 'gpu' in targets)};",
        f"  static constexpr std::size_t CanonicalOrder = {plan.canonical_order or 0};",
        "  // the precision of the canonical forms, of all families: double if a configuration of the",
        "  // build computes in double precision",
        f"  using CanonicalReal = {'double' if plan.canonical_double else 'float'};",
        f"  static constexpr std::size_t CanonicalQuantities = {count};",
        "  // fromCoupledCanonical, by the family of the neighbor (the solids, the fluids, the",
        "  // poroelastic solids, the damaged solids): whether it converts from the canonical form of",
        "  // that family, and the order and the quantities of the form",
        f"  static constexpr std::array<bool, {families}> CoupledHost = {coupled_kernels('cpu')};",
        f"  static constexpr std::array<bool, {families}> CoupledDevice = {coupled_kernels('gpu')};",
        f"  static constexpr std::array<std::size_t, {families}> CoupledCanonicalOrder = {coupled_orders};",
        f"  static constexpr std::array<std::size_t, {families}> CoupledCanonicalQuantities = {coupled_counts};",
        "  // whether fromCoupledCanonical converts into what the corrector reads as the trace of a",
        "  // neighbor of the configuration itself (a damaged solid, with its background stress; a",
        "  // companion whose faces carry their flux at their points), rather than into the",
        "  // contribution of the neighbor to the Godunov state",
        f"  static constexpr bool CoupledIntoNeighborTrace = {boolean(into_trace(aderdg, material))};",
        "};",
        "",
        "} // namespace seissol::generated",
        "",
    ]
    write_if_changed(os.path.join(output_dir, "configboundary.h"), "\n".join(lines))
