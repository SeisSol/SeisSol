# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""The flux of a face in its interface variables, at the points of the face.

The normal flux of a medium reads of a state only the traction on the face and
the velocity that this traction does work with, and it writes them where the
rate of the strain and the rate of the momentum are: without the material (the
operator B of coefficients.WeightEntry), the flux of the state q through a face
with the normal N is

    sum_d N_d B_d^T q = L(N) P(N) q ,

P(N) taking the interface variables out of the state and L(N) handing them to
the quantities. With the scaled outward normal N of a point (the outward normal
times the scale of the flux there), the interface variables of a cell are

- for a solid, the traction t = sigma N and the velocity v;
- for a fluid, its pressure (mean stress) p' and the normal velocity v.N;
- for a poroelastic solid, t and -p, v and the normal filtration velocity q.N,

the ones like a traction first, the ones like a velocity after them (cf.
model::InterfaceVariables). The rate of the strain is the symmetric part of
N v^T, the rate of the momentum t, or p' N; a relaxation mechanism takes the
rate of the strain as well, without its relaxation frequency.

P and L have no entry of the material and need no frame of the face, and what
the Riemann problem of a face makes of the variables of both sides is one matrix
per point, whatever the media (model::interfaceState). So this is the flux of

- a curved cell, whose normal turns along a face;
- a cell whose material varies inside it and whose flux is no handful of scalars
  in the coordinates of the face (aderdg.fluxDecomposes): an anisotropic or a
  poroelastic solid;
- every face of a companion towards a medium of another kind: of another family
  of configurations (see configboundary.py), or an anisotropic solid next to an
  isotropic one;
- every face of a damaged solid towards another medium.

The cells that take it lift without the material, and apply the inverse weight
of their medium at the end (aderdg._configureWeightAdjust). A damaged solid
transports the strain, so that the density alone is left of that, which the
matrices of its faces carry; it reads the stress and the velocity out of what it
transports, and lifts into its strain and its momentum.
"""

from typing import NamedTuple, Optional

import numpy as np
from kernels.quantities import (
    FaceRole,
    QuantityKind,
    extra_face_blocks,
    face_block,
    total_extent,
)
from yateto import Scalar, Tensor
from yateto.type import AddressingMode

#: The component sigma_ij of a symmetric tensor in the order of its components
#: (quantities.VOIGT_ORDER).
VOIGT = ((0, 3, 5), (3, 1, 4), (5, 4, 2))


class Term(NamedTuple):
    """One entry of P or L: `factor` times the component `direction` of the
    normal (or one, where it is None), from `row` of what the operator reads to
    `column` of what it writes."""

    row: int
    column: int
    direction: Optional[int]
    factor: float


def pairs(blocks):
    """How many variables like a traction a cell with the quantities `blocks`
    has at a face, and as many like a velocity."""
    if face_block(blocks, FaceRole.TRACTION).group.kind is QuantityKind.SCALAR:
        return 1
    extra = [
        block
        for block in extra_face_blocks(blocks)
        if block.group.role is FaceRole.EXTRA_TRACTION
    ]
    return 3 + len(extra)


def _extra_block(blocks, role):
    return next(
        block for block in extra_face_blocks(blocks) if block.group.role is role
    )


def trace_terms(blocks):
    """P: the interface variables of a cell from its quantities."""
    count = pairs(blocks)
    traction = face_block(blocks, FaceRole.TRACTION).offset
    velocity = face_block(blocks, FaceRole.VELOCITY).offset
    if count == 1:
        return [Term(traction, 0, None, 1.0)] + [
            Term(velocity + d, 1, d, 1.0) for d in range(3)
        ]
    terms = [
        Term(traction + VOIGT[i][d], i, d, 1.0) for i in range(3) for d in range(3)
    ] + [Term(velocity + i, count + i, None, 1.0) for i in range(3)]
    if count == 4:
        pressure = _extra_block(blocks, FaceRole.EXTRA_TRACTION).offset
        filtration = _extra_block(blocks, FaceRole.EXTRA_VELOCITY).offset
        terms += [Term(pressure, 3, None, -1.0)]
        terms += [Term(filtration + d, 7, d, 1.0) for d in range(3)]
    return terms


def _strain_terms(offset, velocity):
    """The symmetric part of N v^T, tensor components, into the block at
    `offset`, from the velocity at the variables from `velocity` on."""
    terms = []
    for i in range(3):
        for d in range(3):
            factor = 1.0 if i == d else 0.5
            terms.append(Term(velocity + i, offset + VOIGT[i][d], d, factor))
    return terms


def lift_terms(blocks):
    """L: the quantities of the flux, without the material, from the interface
    variables."""
    count = pairs(blocks)
    traction = face_block(blocks, FaceRole.TRACTION)
    velocity = face_block(blocks, FaceRole.VELOCITY).offset
    # the blocks of the strain: the one of the medium, and one per mechanism
    strains = [traction] + [block for block in blocks if block.mechanism is not None]
    terms = []
    if count == 1:
        terms += [Term(1, block.offset, None, 1.0) for block in strains]
        return terms + [Term(0, velocity + d, d, 1.0) for d in range(3)]
    for block in strains:
        terms += _strain_terms(block.offset, count)
    terms += [Term(i, velocity + i, None, 1.0) for i in range(3)]
    if count == 4:
        pressure = _extra_block(blocks, FaceRole.EXTRA_TRACTION).offset
        filtration = _extra_block(blocks, FaceRole.EXTRA_VELOCITY).offset
        terms += [Term(7, pressure, None, -1.0)]
        terms += [Term(3, filtration + d, d, 1.0) for d in range(3)]
    return terms


class Operator:
    """P or L as fixed structures, immediates in the kernel: one for the entries
    without the normal, and one per component of it."""

    def __init__(self, name, terms, shape):
        self.name = name
        self.shape = tuple(shape)
        self.parts = []
        for position, direction in enumerate((None, 0, 1, 2)):
            entries = {}
            for term in terms:
                if term.direction == direction:
                    index = (term.row, term.column)
                    assert index not in entries
                    entries[index] = repr(term.factor)
            if entries:
                structure = Tensor(
                    f"{name}({position})",
                    self.shape,
                    spp=entries,
                    addressing=AddressingMode.IMMEDIATE,
                )
                self.parts.append((direction, structure))

    def pattern(self, axis):
        """Which indices of the axis (0: what it reads, 1: what it writes) have
        an entry."""
        used = np.zeros(self.shape[axis], dtype=bool)
        for _, structure in self.parts:
            used |= structure.spp().as_ndarray().any(axis=1 - axis)
        return used

    def apply(self, source, target, normal, accumulate=False):
        """`target` [point, column] from `source` [point, row], with the
        components `normal` of the normal at the points."""
        statements = []
        for direction, structure in self.parts:
            term = source["nq"] * structure["qk"]
            if direction is not None:
                term = normal[direction]["n"] * term
            first = not accumulate and not statements
            statements.append(target["nk"] <= (term if first else target["nk"] + term))
        return statements


class InterfaceFlux:
    """The correctors of the faces of a cell in the interface variables, for the
    companion or the damaged solid of `aderdg` (see the top of this file)."""

    def __init__(self, aderdg):
        self.aderdg = aderdg
        #: whether the volume term takes the rows of the momentum in the weak
        #: form (aderdg._configureCurvedSplit): the face then lifts the traction
        #: at the face, not its jump to the one of the cell
        self.weak = aderdg.curvilinear
        # the quantities a cell writes on its faces, and those they lift into
        blocks = aderdg.transportBlocks()
        self.quantities = aderdg.numTransportQuantities()
        self.lifted = aderdg.numExtendedQuantities()
        self.nodes = aderdg.numFaceFluxPoints()
        self.pairs = pairs(blocks)
        self.count = 2 * self.pairs
        self.porous = self.pairs == 4

        self.traceOperator = Operator(
            "interfaceTrace", trace_terms(blocks), (self.quantities, self.count)
        )
        self.liftOperator = Operator(
            "interfaceLift",
            lift_terms(aderdg.extendedBlocks()),
            (self.count, self.lifted),
        )
        # what a cell holds of each of its faces: the scaled normal at the
        # points, and the matrix that the jump of the variables goes through
        # there; and for a poroelastic solid, what a skin on the face makes of
        # the filtration of the cell itself
        self.normal = [Tensor(f"faceNormal({d})", (self.nodes,)) for d in range(3)]
        self.matrix = Tensor("interfaceFlux", (self.nodes, self.count, self.count))
        self.skin = (
            Tensor("interfaceSkin", (self.nodes, self.count)) if self.porous else None
        )

        self.values = self._temporary(
            "interfaceValues", self.quantities, self.traceOperator.pattern(0)
        )
        self.jumps = self._temporary("interfaceJump", self.count)
        self.own = self._temporary("interfaceOwn", self.count)
        self.state = self._temporary("interfaceState", self.count)
        self.flux = self._temporary(
            "interfaceProduct", self.lifted, self.liftOperator.pattern(1)
        )
        # the rows of the state the traction of the cell itself comes on top of,
        # where they are weak, and the filtration of the cell
        self.tractions = Tensor(
            "interfaceTractions",
            (self.count, self.count),
            spp={(k, k): "1.0" for k in range(self.pairs)},
            addressing=AddressingMode.IMMEDIATE,
        )
        self.filtration = Tensor(
            "interfaceFiltration",
            (self.count,),
            spp={(self.count - 1,): "1.0"},
            addressing=AddressingMode.IMMEDIATE,
        )

        self._coupled = {}

    def _temporary(self, name, columns, pattern=None):
        """A temporary over the points of a face, with the columns of
        `pattern`."""
        shape = (self.nodes, columns)
        if pattern is not None:
            pattern = np.broadcast_to(pattern, shape).copy()
        return self.aderdg.nodalTemporary(name, shape, pattern)

    def _selection(self, name, pattern):
        """The quantities of `pattern`, as the identity on them; none where
        those are all."""
        if np.all(pattern):
            return None
        size = len(pattern)
        return Tensor(
            name,
            (size, size),
            spp={(q, q): "1.0" for q in np.nonzero(pattern)[0]},
            addressing=AddressingMode.IMMEDIATE,
        )

    def operands(self, prefix, clone):
        """The operands of a face in a kernel that takes all of them at once
        (aderdg._configureFusedFaces): copies of the ones of a single face, made
        by `clone(tensor, name)`."""
        result = []
        for face in range(4):
            result.append(
                {
                    "normal": [
                        clone(component, f"{prefix}Normals({face},{d})")
                        for d, component in enumerate(self.normal)
                    ],
                    "matrix": clone(self.matrix, f"{prefix}InterfaceFlux({face})"),
                    "skin": (
                        clone(self.skin, f"{prefix}InterfaceSkin({face})")
                        if self.porous
                        else None
                    ),
                }
            )
        return result

    def _read(
        self, trace, operator, selection, values, variables, normal, reflect=False
    ):
        """The interface variables at the points of the face, into `variables`,
        from the modes `trace`; `reflect` reads a trace in the neighbor's
        parametrisation of the face."""
        aderdg = self.aderdg
        term = aderdg.traceToFace[aderdg.t("nl")]
        column = "q" if selection is None else "r"
        if reflect:
            term = term * aderdg.traceReflection[aderdg.t("lm")] * trace["m" + column]
        else:
            term = term * trace["l" + column]
        if selection is not None:
            term = term * selection["rq"]
        return [values["nq"] <= term] + operator.apply(values, variables, normal)

    def _lift(self, face, state, normal, target, accumulate):
        """What the variables `state` at the points of the face `face` lift into
        `target`."""
        aderdg = self.aderdg
        flux = aderdg.definedOnce(self.flux)
        lifted = aderdg.faceLift(face) * flux["np"]
        return self.liftOperator.apply(state, flux, normal) + [
            target["kp"] <= (target["kp"] + lifted if accumulate else lifted)
        ]

    def _ownSelection(self):
        if not hasattr(self, "_selected"):
            self._selected = self._selection(
                "interfaceInputs", self.traceOperator.pattern(0)
            )
        return self._selected

    def corrector(
        self, face, own, neighbor, target, operands=None, jump=None, accumulate=True
    ):
        """The corrector of a face towards a neighbor of the family of the cell,
        or without one: the matrix of the face applied to the jump of the two
        traces of the face, the neighbor's less the cell's own, in the interface
        variables.

        That is the state at the face less the one of the cell. Where the rows of
        the momentum are weak, they take the state at the face itself: the
        traction of the cell's own trace comes on top. And next to a skin, the
        pore pressure jumps with the filtration through it: the state of the face
        then moves with the filtration of the cell even where both sides have the
        same state (interfaceSkin). A face without neighbor reads a trace of
        zeros, and has the matrix for the cell's own trace alone.

        `own` and `neighbor` are the traces, the neighbor's in its own
        parametrisation of the face; `jump` is a temporary of their shape."""
        aderdg = self.aderdg
        operands = operands or {}
        normal = operands.get("normal", self.normal)
        matrix = operands.get("matrix", self.matrix)
        skin = operands.get("skin", self.skin)
        jump = aderdg.definedOnce(jump)
        jumps = aderdg.definedOnce(self.jumps)
        state = aderdg.definedOnce(self.state)
        selection = self._ownSelection()

        statements = [jump["mq"] <= aderdg.reflectedTrace(neighbor) - own["mq"]]
        statements += self._read(
            jump,
            self.traceOperator,
            selection,
            aderdg.definedOnce(self.values),
            jumps,
            normal,
        )
        statements.append(state["nl"] <= matrix["nkl"] * jumps["nk"])
        if self.weak or self.porous:
            variables = aderdg.definedOnce(self.own)
            statements += self._read(
                own,
                self.traceOperator,
                selection,
                aderdg.definedOnce(self.values),
                variables,
                normal,
            )
            if self.weak:
                statements.append(
                    state["nl"] <= state["nl"] + variables["nk"] * self.tractions["kl"]
                )
            if self.porous:
                statements.append(
                    state["nl"]
                    <= state["nl"] + variables["nk"] * self.filtration["k"] * skin["nl"]
                )
        return statements + self._lift(face, state, normal, target, accumulate)

    def exteriorState(self, face, variables, target):
        """What the state outside of a face adds to its flux, on top of the
        corrector, which reads zeros there: the matrix of the face applied to the
        interface variables `variables` of that state at the points, as the
        corrector applies it to those of a neighbor."""
        state = self.aderdg.definedOnce(self.state)
        return [state["nl"] <= self.matrix["nkl"] * variables["nk"]] + self._lift(
            face, state, self.normal, target, True
        )

    def prescribedState(self, face, exterior, target):
        """The same for a state that is prescribed at the points of the face, in
        the quantities of the cell."""
        variables = self.aderdg.definedOnce(self.jumps)
        return self.traceOperator.apply(
            exterior, variables, self.normal
        ) + self.exteriorState(face, variables, target)

    def coupledOperands(self, family, blocks, own, background=False):
        """What the corrector of a face towards a neighbor whose trace has the
        quantities `blocks`, the family with the index `family`, reads:
        the trace in the face basis of the cell (coupledTrace), and the matrices
        that make the state at the face of the variables of the cell
        (couplingOwn) and of the neighbor (couplingNeighbor). `own` tells whether
        the trace is one of the cell's own family, in the quantities of the
        cell, and `background` whether a background stress comes on top
        (couplingBackground; see configboundary.carries_background)."""
        if family in self._coupled:
            return self._coupled[family]
        aderdg = self.aderdg
        quantities = self.quantities if own else total_extent(blocks)
        count = 2 * pairs(blocks)
        operator = (
            self.traceOperator
            if own
            else Operator(
                f"coupledTraceOperator{family}",
                trace_terms(blocks),
                (quantities, count),
            )
        )
        pattern = operator.pattern(0)
        trace = aderdg.faceTrace
        operands = {
            "trace": type(trace)(
                f"coupledTrace({family})",
                trace.optName(),
                trace.optSize(),
                trace.optPos(),
                (aderdg.num2DBasisFunctions(), quantities),
            ),
            "matrix": Tensor(
                f"couplingNeighbor({family})", (self.nodes, count, self.count)
            ),
            "operator": operator,
            "selection": (
                self._ownSelection()
                if own
                else self._selection(f"coupledInputs{family}", pattern)
            ),
            "values": self._temporary(f"coupledValues{family}", quantities, pattern),
            "variables": self._temporary(f"coupledVariables{family}", count),
            "background": background,
        }
        self._coupled[family] = operands
        return operands

    def couplingOwn(self):
        """The matrix of the cell's own side of a face with a corrector of its
        own (coupledCorrector)."""
        if not hasattr(self, "_couplingOwn"):
            self._couplingOwn = Tensor(
                "couplingOwn", (self.nodes, self.count, self.count)
            )
        return self._couplingOwn

    def couplingBackground(self):
        """What a background stress makes of the state at the points of a face
        with a corrector of its own, per unit of time."""
        if not hasattr(self, "_couplingBackground"):
            self._couplingBackground = Tensor(
                "couplingBackground", (self.nodes, self.count)
            )
        return self._couplingBackground

    def backgroundVariables(self, family=None):
        """The interface variables that a damaged solid at rest has at the points
        of a face, per unit of time, from the trace it writes there: the one of
        the cell itself (faceTrace), or of a neighbor of the family with the index
        `family` (coupledTrace), read as coupledCorrector reads it. The setup of
        the face forms couplingBackground from them."""
        if family is None:
            count = self.count
            operator = self.traceOperator
            selection = self._ownSelection()
            values = self.values
            trace = self.aderdg.faceTrace
        else:
            operands = self._coupled[family]
            count = operands["variables"].shape()[-1]
            operator = operands["operator"]
            selection = operands["selection"]
            values = operands["values"]
            trace = operands["trace"]
        return self._read(
            trace,
            operator,
            selection,
            self.aderdg.definedOnce(values),
            Tensor("backgroundVariables", (self.nodes, count)),
            self.normal,
            reflect=family is not None,
        )

    def coupledCorrector(self, face, family):
        """The corrector of a face towards a neighbor of another kind, the
        family with the index `family` (coupledOperands): the interface variables
        of both sides, each with the matrix of its side, which hold whatever the
        two media make of each other there (model::interfaceState), less the
        state of the cell itself as its volume term wants it (see
        corrector); and next to a damaged solid, what its background stress makes
        of that over the interval of the traces."""
        aderdg = self.aderdg
        operands = self._coupled[family]
        own = aderdg.definedOnce(self.own)
        neighbor = aderdg.definedOnce(operands["variables"])
        state = aderdg.definedOnce(self.state)
        target = aderdg.extendedQTensor()
        statements = self._read(
            aderdg.faceTrace,
            self.traceOperator,
            self._ownSelection(),
            aderdg.definedOnce(self.values),
            own,
            self.normal,
        )
        statements += self._read(
            operands["trace"],
            operands["operator"],
            operands["selection"],
            aderdg.definedOnce(operands["values"]),
            neighbor,
            self.normal,
            reflect=True,
        )
        statements += [
            state["nl"] <= self.couplingOwn()["nkl"] * own["nk"],
            state["nl"] <= state["nl"] + operands["matrix"]["nkl"] * neighbor["nk"],
        ]
        if operands["background"]:
            statements.append(
                state["nl"]
                <= state["nl"] + Scalar("interval") * self.couplingBackground()["nl"]
            )
        return statements + self._lift(face, state, self.normal, target, True)
