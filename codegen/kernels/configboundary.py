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

The families (FAMILIES: the solids, the fluids, the poroelastic solids and the
damaged solids) pose the Riemann problem in different quantities, but the cells
of any two of them can be face neighbors as well: their families are coupled. A cell of the one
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

A companion, i.e. a configuration whose material varies inside a cell or whose
cells are curved, has no operator of the side of the neighbor that a
contribution to the Godunov state could be applied with, and neither has a
damaged solid, whose flux is no matrix of its state. Their faces towards another
family take a corrector of their own instead, in the interface variables of the
face at its points (interfaceflux.py):

- fromCoupledCanonical(family), of such a cell: as fromCanonical, from the
  canonical form of the coupled family `family` into coupledTrace(family): the
  trace of the neighbor in its own quantities, in the face basis and in the
  precision of the cell. It stays in the parametrisation of the neighbor, as any
  trace of a neighbor does.
- coupledCorrector(face, family): the corrector of the face `face` towards a
  neighbor whose trace has the quantities of the family `family`. The media of
  both sides enter in the matrices of the face at its points (couplingOwn,
  couplingNeighbor(family); see model::interfaceState).

A face of a fault computes in the configuration of one of its two sides (see
dr::faultConfig). It reads a side of another one as that side would write its
trace in the configuration of the face, and hands that side the state it imposes:
at the points of the face if both have the same ones, and as a trace again
otherwise (dynamic_rupture.addFaultExchange). The traces convert as above;
between two families that can meet at a fault (FAULT_FAMILIES), with

- fromFaultCanonical(family): as fromCanonical, from the canonical form of the
  coupled family `family`: the stress and the velocity of the solid, which are
  what the friction acts on, and zeros for what the other family does not have
  (the pressure and the flux of the fluid of a poroelastic solid) or what no
  fault imposes (the strain and the internal variables of a damaged one).

An anisotropic solid is of the family of the isotropic ones, but no isotropic
one stands in for it. The scalars that a face of an isotropic solid carries at
its points (aderdg.nodalFaceFlux) only know isotropic media, so the faces of such
a companion towards an anisotropic solid take the corrector of their own as
well, with the index of the family of the cell itself, and read the trace of the
neighbor as any other within the family.

A damaged solid (equations/damage.py) is a family of its own. Its cells hand
their neighbors all that they transport (see NonLinearCK), and that is the
canonical form of its family: its strain and its velocity, the stress it
evaluates, its internal variables, and the bounds of its wave speeds, which are
constant along the face and so the same in every order of the basis. A
cell of another family reads the stress and the velocity out of it
(RIEMANN_READS). That stress is the total one, the background of the initial
strain included, while the cells of the other families carry the perturbation of
a background: a face between the two takes the neighbor to carry the background
stress sigma0 of the damaged cell (model::DamageMaterial::backgroundStress), and
both sides take it off what the damaged one writes. As the traces are time
integrals, it enters them times the interval of the cell that reads them (the
scalar `interval`):

- where the neighbor has a matrix on its face (coupling), that has one row more:
  the contribution of -sigma0 to the Godunov state, on the constant function of
  the face basis (faceOne);
- in a corrector of its own, a face keeps what sigma0 makes of the state at its
  points (couplingBackground). The setup reads sigma0 out of the trace that a
  damaged cell at rest writes (backgroundTransport, backgroundVariables), so that
  it also takes a background off that varies inside the cell or that a curved
  face does not see alike everywhere, to rounding.
"""

import os
from typing import Dict, NamedTuple, Optional, Tuple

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
from yateto.type import AddressingMode, Datatype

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
    "damage": "damage",
}

#: The damaged solids, a family of their own (see the top of this file).
DAMAGE = "damage"

#: The families, by the materials whose quantities their Riemann problems have:
#: the solids, the fluids, the poroelastic solids and the damaged solids. The
#: index of a family is its position here, as model::familyIndex has it. The
#: cells of any two families can be face neighbors: their families are coupled.
FAMILIES = ("elastic", "acoustic", "poroelastic", DAMAGE)

#: The quantities of the canonical form of each family, as its equations lay them
#: out: the ones of its Riemann problem, or all that a damaged solid transports
#: (NonLinearCK.transportGroups).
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
    DAMAGE: (
        QuantityGroup("eps", QuantityKind.SYM_TENSOR2),
        QuantityGroup("v", QuantityKind.VECTOR, FaceRole.VELOCITY),
        QuantityGroup("sigma", QuantityKind.SYM_TENSOR2, FaceRole.TRACTION),
        QuantityGroup("alpha", QuantityKind.INVARIANT),
        QuantityGroup("breakage", QuantityKind.INVARIANT),
        QuantityGroup("waveIntegral", QuantityKind.INVARIANT),
        QuantityGroup("shearIntegral", QuantityKind.INVARIANT),
    ),
}

#: The groups of the canonical form of a family that a coupling matrix reads
#: (coupling), in its order, where those are not all of them: the stress and the
#: velocity of a damaged solid, as an elastic one lays them out.
RIEMANN_READS = {DAMAGE: ("sigma", "v")}

#: The families whose cells can lie on a fault (cf. SupportsDR of the C++
#: material models).
FAULT_FAMILIES = ("elastic", "poroelastic", DAMAGE)


def family(args):
    """What the configurations whose cells can be face neighbors share."""
    return (RIEMANN_MATERIAL[args.equations], args.multipleSimulations)


class FaultExchange(NamedTuple):
    """What the kernels of a face of a fault between two configurations need to
    know of the build (dynamic_rupture.addFaultExchange)."""

    #: the datatype of the configuration
    real: Datatype
    #: the one of what the two sides hand each other: of the canonical forms
    wide: Datatype
    #: what the kernels are generated for
    targets: Tuple[str, ...]
    #: whether a face of another medium takes the background stress of the cell off
    #: its traces (see carries_background)
    background: bool = False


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
    #: whether an isotropic solid has an anisotropic one in the build that its
    #: cells can be face neighbors of
    anisotropic: bool = False


def is_double(args):
    """Whether the configuration of `args` computes in double precision."""
    return args.precision in ["d", "f64"]


def plans(config_args):
    """Per configuration: its Plan. The canonical form of a family has the
    largest order of the family in the build, and double precision if any
    configuration of the build has it. toCanonical and fromCanonical exist for
    the configurations of a family with more than one configuration in the
    build; toCanonical and fromCoupledCanonical for those of a family that
    another family in the build is coupled to, for each of them."""
    canonical_double = any(is_double(args) for args in config_args)
    orders = {}
    counts = {}
    for args in config_args:
        key = family(args)
        orders[key] = max(orders.get(key, 0), args.order)
        # a companion of a configuration (a material that varies inside a cell, curved cells)
        # writes its traces as the configuration does, and a cell reads them as they are
        # (kernels::traceCompatible): only the configurations themselves count. Not so for a
        # damaged solid: the derivatives in time of a companion reach more modes of a face
        companion = getattr(args, "material_nodal", False) or getattr(
            args, "curvilinear", False
        )
        if not companion or key[0] == DAMAGE:
            counts[key] = counts.get(key, 0) + 1

    result = []
    for args in config_args:
        material, simulations = family(args)
        coupled = {
            other: orders[(other, simulations)]
            for other in FAMILIES
            if other != material and (other, simulations) in orders
        }
        with_family = counts.get((material, simulations), 0) > 1
        anisotropic = (
            material == "elastic"
            and args.equations != "anisotropic"
            and any(
                other.equations == "anisotropic"
                and other.multipleSimulations == simulations
                for other in config_args
            )
        )
        result.append(
            Plan(
                canonical_order=(
                    orders[(material, simulations)] if with_family or coupled else None
                ),
                canonical_double=canonical_double,
                from_family=with_family,
                coupled=coupled,
                anisotropic=anisotropic,
            )
        )
    return result


def num_bases(order):
    """The number of basis functions of a cell."""
    return order * (order + 1) * (order + 2) // 6


def num_face_bases(order):
    """The number of basis functions of a face."""
    return order * (order + 1) // 2


def _dense(tensor):
    matrix = np.zeros(tensor.shape())
    for index, value in tensor.values().items():
        matrix[index] = float(value)
    return matrix


def canonical_quantities(aderdg, material):
    """The quantities of the canonical form of the family that poses the Riemann
    problem in `material`, which every configuration of the family hands its
    neighbors first, in the same order."""
    groups = RIEMANN_GROUPS[material]
    handed = tuple(block.group for block in aderdg.transportBlocks())
    assert handed[: len(groups)] == groups, f"{aderdg.name()} hands others {handed}"
    return total_extent(layout(groups))


def _riemann_reads(name):
    """What a coupling matrix reads of the canonical form of the family `name`,
    as the indices of the quantities there; None where that is all of it."""
    if name not in RIEMANN_READS:
        return None
    blocks = {block.group.name: block for block in layout(RIEMANN_GROUPS[name])}
    return [
        blocks[group].offset + k
        for group in RIEMANN_READS[name]
        for k in range(blocks[group].extent)
    ]


def carries_background(material, neighbor):
    """Whether a face between cells of the families `material` and `neighbor`
    takes a background stress off the traces: where one of them is a damaged
    solid (see the top of this file)."""
    return DAMAGE in (material, neighbor)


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
        _add_family_kernels(
            generator,
            aderdg,
            matrices_dir,
            plan.canonical_order,
            plan.from_family,
            material,
            canonical_type(plan),
            precision,
            targets,
        )
    _add_fault_kernels(
        generator, aderdg, plan, material, canonical_type(plan), precision, targets
    )
    if takes_correctors(aderdg):
        _add_coupled_correctors(
            generator,
            aderdg,
            plan,
            material,
            canonical_type(plan),
            precision,
            targets,
        )
    elif plan.coupled:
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


def takes_correctors(aderdg):
    """Whether the faces of the configuration of `aderdg` towards media of
    another kind take a corrector of their own (coupledCorrector), as those of a
    companion and of a damaged solid do (see the top of this file)."""
    return aderdg.interface is not None


def corrector_families(aderdg, plan, material):
    """The families, by name, whose cells a face of the configuration of
    `aderdg` takes a corrector of its own towards: the coupled ones, and the one
    of the configuration (`material`) itself where an anisotropic solid may be
    the neighbor of an isotropic one with scalars at the points of its faces."""
    if not takes_correctors(aderdg):
        return []
    own = plan.anisotropic and aderdg.nodalFaceFlux
    return [
        name for name in FAMILIES if name in plan.coupled or (own and name == material)
    ]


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
    material,
    wide,
    precision,
    targets,
):
    """Adds toCanonical and, if `from_family`, fromCanonical, with the
    canonical form of the family of `material`, of datatype `wide`."""
    real = Datatype.F64 if precision == "double" else Datatype.F32
    assert real == wide or wide == Datatype.F64

    trace = aderdg.faceTrace
    converted = aderdg.faceTraceNeighbor
    modes = aderdg.num2DBasisFunctions()
    quantities = aderdg.numTransportQuantities()
    canonical_modes = num_face_bases(canonical_order)
    canonical_count = canonical_quantities(aderdg, material)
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
    reads = {}
    for name, coupled_order in coupled.items():
        index = FAMILIES.index(name)
        coupled_count = total_extent(layout(RIEMANN_GROUPS[name]))
        coupled_modes = num_face_bases(coupled_order)

        shape[index] = (coupled_modes, coupled_count)
        canonical[index] = _fused(
            trace, f"coupledCanonicalTrace({index})", shape[index], datatype=wide
        )

        # per face: the quantities of the neighbor (RIEMANN_READS) into the
        # contribution of the neighbor to the Godunov state, in the quantities of
        # the cell and in the precision of the configuration; and next to a
        # damaged solid, as the last row, the contribution of the background
        # stress that the cell does not carry (see the top of this file)
        read = _riemann_reads(name)
        rows = coupled_count if read is None else len(read)
        background = carries_background(material, name)
        coupling[index] = Tensor(
            f"coupling({index})", (rows + background, quantities), datatype=real
        )
        reads[index] = (
            None
            if read is None
            else Tensor(
                f"coupledReads({index})",
                (coupled_count, rows + background),
                spp={(q, row): "1.0" for row, q in enumerate(read)},
                addressing=AddressingMode.IMMEDIATE,
            )
        )
        assert not background or read is not None

        # the face basis: projected from a larger order, padded from a smaller one
        change[index] = (
            _change_of_order(
                aderdg, modes, coupled_modes, f"coupledChangeOfOrder({index})", real
            )
            if coupled_modes != modes
            else None
        )

    # for the background stress of a damaged neighbor: the interval the traces
    # integrate over, the constant function on the face basis, and the row of the
    # coupling matrix that holds it
    backgrounds = {}
    for name in coupled:
        if not carries_background(material, name):
            continue
        index = FAMILIES.index(name)
        rows = coupling[index].shape()[0]
        backgrounds[index] = (
            Scalar("interval")
            * _fused_constant(trace, "faceOne", _face_one(aderdg), real)["k"]
            * Tensor(
                "couplingBackgroundRow",
                (rows,),
                spp={(rows - 1,): "1.0"},
                addressing=AddressingMode.IMMEDIATE,
            )["q"]
            * coupling[index]["qp"]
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
            product = aderdg.traceReflection[aderdg.t("km")]
            if change[index] is None:
                product = product * narrow["mr"]
            else:
                product = product * change[index]["ml"] * narrow["lr"]
            if reads[index] is None:
                product = product * coupling[index]["rp"]
            else:
                product = product * reads[index]["rq"] * coupling[index]["qp"]
            if index in backgrounds:
                # (constant on the face, so the reflection keeps it)
                product = product + backgrounds[index]
            return narrowing + [converted["kp"] <= product]

        generator.addFamily(
            f"{prefix}fromCoupledCanonical",
            parameterSpaceFromRanges(sorted(canonical)),
            fromCoupledCanonical,
            target=target,
        )


def fault_families(plan, material):
    """The families, by name, that a face of a fault can have between the cells
    of the configuration, whose equations pose the Riemann problem in
    `material`, and those of another family."""
    if material not in FAULT_FAMILIES:
        return []
    return [name for name in FAULT_FAMILIES if name in plan.coupled]


def fault_exchange(plan, material, precision, targets):
    """The FaultExchange of the configuration, whose equations pose the Riemann
    problem in `material`; None if the cell on the other side of a fault is always
    in the same configuration."""
    own = plan.from_family and material in FAULT_FAMILIES
    others = fault_families(plan, material)
    if not own and not others:
        return None
    return FaultExchange(
        real=Datatype.F64 if precision == "double" else Datatype.F32,
        wide=canonical_type(plan),
        targets=tuple(targets),
        background=material == DAMAGE and len(others) > 0,
    )


def _add_fault_kernels(generator, aderdg, plan, material, wide, precision, targets):
    """Adds the family fromFaultCanonical, over the index of the coupled family
    (see the top of this file), whose canonical forms are of datatype `wide`."""
    real = Datatype.F64 if precision == "double" else Datatype.F32
    trace = aderdg.faceTrace
    modes = aderdg.num2DBasisFunctions()
    own = {block.group.role: block for block in layout(RIEMANN_GROUPS[material])}

    shape = {}
    canonical = {}
    change = {}
    select = {}
    for name in fault_families(plan, material):
        index = FAMILIES.index(name)
        blocks = layout(RIEMANN_GROUPS[name])
        shape[index] = (num_face_bases(plan.coupled[name]), total_extent(blocks))
        canonical[index] = _fused(
            trace, f"coupledCanonicalTrace({index})", shape[index], datatype=wide
        )
        change[index] = _change_of_order(
            aderdg, modes, shape[index][0], f"faultChangeOfOrder({index})", real
        )
        # by the roles of the groups: the stress and the velocity
        mapping = np.zeros((shape[index][1], aderdg.numTransportQuantities()))
        for block in blocks:
            if block.group.role in (FaceRole.TRACTION, FaceRole.VELOCITY):
                for k in range(block.extent):
                    mapping[block.offset + k, own[block.group.role].offset + k] = 1.0
        select[index] = Tensor(
            f"faultSelect({index})",
            mapping.shape,
            mapping,
            CSCMemoryLayout,
            datatype=real,
        )
    if not canonical:
        return

    for target in targets:
        prefix = generate_kernel_name_prefix(target)

        def fromFaultCanonical(index):
            source = canonical[index]
            statements = []
            if real != wide:
                narrow = _fused(
                    trace,
                    f"{prefix}narrowCoupledCanonicalTrace({index})",
                    shape[index],
                    datatype=real,
                    temporary=True,
                )
                statements.append(narrow["lq"] <= cast(source["lq"], real))
                source = narrow
            statements.append(
                aderdg.faceTraceNeighbor["kp"]
                <= change[index]["kl"] * source["lq"] * select[index]["qp"]
            )
            return statements

        generator.addFamily(
            f"{prefix}fromFaultCanonical",
            parameterSpaceFromRanges(sorted(canonical)),
            fromFaultCanonical,
            target=target,
        )


def _add_coupled_correctors(
    generator, aderdg, plan, material, wide, precision, targets
):
    """Adds the kernels of the faces of a cell that take a corrector of their
    own (see the top of this file): the family fromCoupledCanonical, over
    the index of the coupled family of the neighbor (see FAMILIES), whose
    canonical forms are of datatype `wide`, and the family coupledCorrector, over
    the face and that index."""
    real = Datatype.F64 if precision == "double" else Datatype.F32
    assert real == wide or wide == Datatype.F64

    trace = aderdg.faceTrace
    modes = aderdg.num2DBasisFunctions()

    operands = {}
    shape = {}
    canonical = {}
    change = {}
    for name in corrector_families(aderdg, plan, material):
        index = FAMILIES.index(name)
        blocks = layout(RIEMANN_GROUPS[name])
        operands[index] = aderdg.interface.coupledOperands(
            index,
            blocks,
            own=name not in plan.coupled,
            background=carries_background(material, name),
        )
        if name not in plan.coupled:
            continue
        coupled_modes = num_face_bases(plan.coupled[name])
        shape[index] = (coupled_modes, total_extent(blocks))
        canonical[index] = _fused(
            trace, f"coupledCanonicalTrace({index})", shape[index], datatype=wide
        )
        change[index] = (
            _change_of_order(
                aderdg, modes, coupled_modes, f"coupledChangeOfOrder({index})", real
            )
            if coupled_modes != modes
            else None
        )
    if not operands:
        return

    for target in targets:
        prefix = generate_kernel_name_prefix(target)

        def fromCoupledCanonical(index):
            source = canonical[index]
            converted = operands[index]["trace"]
            if change[index] is None:
                term = source["kp"]
                return converted["kp"] <= (cast(term, real) if real != wide else term)
            if real == wide:
                return converted["kp"] <= change[index]["kl"] * source["lp"]
            narrow = _fused(
                trace,
                f"{prefix}narrowCoupledCanonicalTrace({index})",
                shape[index],
                datatype=real,
                temporary=True,
            )
            return [
                narrow["lp"] <= cast(source["lp"], real),
                converted["kp"] <= change[index]["kl"] * narrow["lp"],
            ]

        if canonical:
            generator.addFamily(
                f"{prefix}fromCoupledCanonical",
                parameterSpaceFromRanges(sorted(canonical)),
                fromCoupledCanonical,
                target=target,
            )

        with aderdg.singleDefinitions(target == "gpu"):
            generator.addFamily(
                f"{prefix}coupledCorrector",
                parameterSpaceFromRanges(range(4), sorted(operands)),
                aderdg.interface.coupledCorrector,
                target=target,
            )

    # what the setup of a face forms the background stress of a damaged side from
    if any(operand["background"] for operand in operands.values()):
        damaged = None if material == DAMAGE else FAMILIES.index(DAMAGE)
        generator.add(
            "backgroundVariables",
            aderdg.interface.backgroundVariables(damaged),
            target="cpu",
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

    def faults(target):
        # next to a side of the own family, fromCanonical converts
        families = fault_families(plan, material) + [material] * (
            plan.from_family and material in FAULT_FAMILIES
        )
        return per_family(lambda name: boolean(name in families and target in targets))

    correctors = corrector_families(aderdg, plan, material)

    def coupled_correctors(target):
        return per_family(
            lambda name: boolean(name in correctors and target in targets)
        )

    backgrounds = per_family(
        lambda name: boolean(
            (name in plan.coupled or name in correctors)
            and carries_background(material, name)
        )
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
        "  // whether a face towards another medium takes a corrector of its own (a companion, a",
        "  // damaged solid), which reads what fromCoupledCanonical converts as the trace of the",
        "  // neighbor, rather than as the contribution of the neighbor to the Godunov state",
        f"  static constexpr bool CoupledCorrectors = {boolean(takes_correctors(aderdg))};",
        "  // coupledCorrector, by the family of the neighbor, the one of the configuration included,",
        "  // where an anisotropic solid may be the neighbor of an isotropic one",
        f"  static constexpr std::array<bool, {families}> CorrectorHost = {coupled_correctors('cpu')};",
        f"  static constexpr std::array<bool, {families}> CorrectorDevice = {coupled_correctors('gpu')};",
        "  // by the family of the neighbor: whether a face takes the background stress of a damaged",
        "  // solid on either side off the traces",
        f"  static constexpr std::array<bool, {families}> CoupledBackground = {backgrounds};",
        "  // whether a fault can lie between the configuration and another one, by the family of that",
        "  // one: the conversion of its traces for the face, fromFaultCanonical next to another family",
        "  // and fromCanonical within the own one, and what hands it the state that the face imposes",
        "  // (dynamicRupture::kernel::toFaultState to fromFaultChangeTraceAbsorbing)",
        f"  static constexpr std::array<bool, {families}> FaultHost = {faults('cpu')};",
        f"  static constexpr std::array<bool, {families}> FaultDevice = {faults('gpu')};",
        "};",
        "",
        "} // namespace seissol::generated",
        "",
    ]
    write_if_changed(os.path.join(output_dir, "configboundary.h"), "\n".join(lines))
