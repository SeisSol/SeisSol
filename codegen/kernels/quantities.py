# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Declarative description of a material's quantity layout.

A material states its layout as two lists of groups: the primary quantities,
and -- for materials with relaxation -- one mechanism block. How often the
mechanism block is instantiated along the quantity axis is a property of the
solver, not of the material: the fused layout repeats it once per mechanism,
the split layout carries a single copy and puts the mechanism index into a
separate tensor dimension. The two lists are therefore combined in exactly one
place, :func:`layout`, and everything that follows from the layout -- rotation
sparsity, the face selectors, the offset of the velocity components -- is
derived here rather than spelled out per material.
"""

from dataclasses import dataclass
from enum import Enum
from typing import Optional

import numpy as np
from kernels.output import write_if_changed


class QuantityKind(Enum):
    """How a group of quantities transforms under the face rotation."""

    #: One component standing for an isotropic tensor, e.g. a pressure. It is
    #: rotation invariant, but it carries a normal traction and it enters a
    #: trace three times over.
    SCALAR = "scalar"
    VECTOR = "vector"
    SYM_TENSOR2 = "sym_tensor2"
    #: One component that rides along: rotation invariant, no traction, no
    #: trace. An internal variable of the rheology, or a coefficient the face
    #: coupling needs to read but not to transform.
    INVARIANT = "invariant"


#: Number of components each kind occupies along the quantity axis.
EXTENT = {
    QuantityKind.SCALAR: 1,
    QuantityKind.VECTOR: 3,
    QuantityKind.SYM_TENSOR2: 6,
    QuantityKind.INVARIANT: 1,
}

#: Component order of a symmetric second-order tensor.
VOIGT_ORDER = ("xx", "yy", "zz", "xy", "yz", "xz")

#: Components of a symmetric second-order tensor that carry the traction of a
#: face whose normal is the local x axis, i.e. sigma_xx, sigma_xy, sigma_xz.
SYM_TENSOR2_TRACTION = (0, 3, 5)

#: The components that are normal to the two directions in the face, i.e.
#: sigma_yy and sigma_zz. They carry no traction of that face, but the flux
#: across it reads them.
SYM_TENSOR2_TRANSVERSE = (1, 2)

#: Number of rows in the face-local traction and velocity vectors.
FACE_VECTOR_ROWS = 3


class FaceRole(Enum):
    """Whether and how a group takes part in the face-local quantities.

    ``TRACTION`` and ``VELOCITY`` mark the groups that carry the mechanical
    traction and velocity vectors. ``EXTRA_*`` groups append one further row
    each, below those vectors; only their normal component participates.
    """

    NONE = "none"
    TRACTION = "traction"
    VELOCITY = "velocity"
    EXTRA_TRACTION = "extra_traction"
    EXTRA_VELOCITY = "extra_velocity"


@dataclass(frozen=True)
class QuantityGroup:
    """A contiguous run of quantities that share a transformation behaviour."""

    name: str
    kind: QuantityKind
    role: FaceRole = FaceRole.NONE

    @property
    def extent(self) -> int:
        """The number of quantities."""
        return EXTENT[self.kind]


@dataclass(frozen=True)
class Block:
    """One instantiation of a group, placed at a concrete offset."""

    group: QuantityGroup
    offset: int
    #: Index of the mechanism this block belongs to, or None for a primary group.
    mechanism: Optional[int] = None

    @property
    def extent(self) -> int:
        """The number of quantities."""
        return self.group.extent

    @property
    def slice(self) -> slice:
        """The quantities as a slice of the axis."""
        return slice(self.offset, self.offset + self.extent)


def layout(primary, mechanism=(), repetitions=0):
    """Places the primary groups, then ``repetitions`` copies of the mechanism
    block, and returns the resulting blocks in quantity order."""
    if repetitions < 0:
        raise ValueError("repetitions must not be negative")
    blocks = []
    offset = 0
    for group in primary:
        blocks.append(Block(group, offset))
        offset += group.extent
    for rep in range(repetitions):
        for group in mechanism:
            blocks.append(Block(group, offset, rep))
            offset += group.extent
    return blocks


def total_extent(blocks) -> int:
    """Number of quantities the blocks occupy."""
    return sum(block.extent for block in blocks)


def voigt_weights(blocks):
    """The weights that turn the forward face rotation into its inverse.

    The inverse of the rotation is not its transpose: a symmetric second-order
    tensor in Voigt form carries its shear components with a factor of two, so
    ``Tinv[k][q] = w[k] T[q][k] / w[q]`` with w one half on those components and
    one everywhere else. A vector rotation is orthogonal and a scalar does not
    rotate at all, so both keep a weight of one.
    """
    weights = []
    for block in blocks:
        if block.group.kind is QuantityKind.SYM_TENSOR2:
            weights += [1.0, 1.0, 1.0] + [0.5] * (block.extent - 3)
        else:
            weights += [1.0] * block.extent
    return weights


def rotation_spp(blocks):
    """Sparsity of the face rotation matrix: one dense block per group."""
    size = total_extent(blocks)
    spp = np.zeros((size, size), dtype=bool)
    for block in blocks:
        spp[block.slice, block.slice] = True
    return spp


def _face_vector_rows(block):
    """(row, quantity) pairs feeding the face-local vector of ``block``."""
    kind = block.group.kind
    if kind is QuantityKind.SYM_TENSOR2:
        return [
            (row, block.offset + component)
            for row, component in enumerate(SYM_TENSOR2_TRACTION)
        ]
    if kind is QuantityKind.VECTOR:
        return [(row, block.offset + row) for row in range(FACE_VECTOR_ROWS)]
    if kind is QuantityKind.SCALAR:
        # An isotropic stress carries a normal traction only, so the shear rows
        # of the face-local vector stay structurally empty.
        return [(0, block.offset)]
    if kind is QuantityKind.INVARIANT:
        raise ValueError(
            "an invariant group carries no traction and no velocity; give the "
            "group that does the face role"
        )
    raise ValueError(f"no face vector defined for {kind}")


def face_components(block):
    """The quantities of one block, by the part they play across a face.

    ``normal`` is the component along the face normal, ``shears`` the two that
    go with the two directions in the face, in that order, and ``transverse``
    the ones normal to those two directions. A scalar has only a normal
    component -- an isotropic stress carries no shear -- and a vector has no
    transverse one.
    """
    kind = block.group.kind
    offset = block.offset
    if kind is QuantityKind.SYM_TENSOR2:
        normal, *shears = (offset + c for c in SYM_TENSOR2_TRACTION)
        transverse = [offset + c for c in SYM_TENSOR2_TRANSVERSE]
        return offset + SYM_TENSOR2_TRACTION[0], list(shears), transverse
    if kind is QuantityKind.VECTOR:
        return offset, [offset + 1, offset + 2], []
    if kind is QuantityKind.SCALAR:
        return offset, [], []
    raise ValueError(f"no face components defined for {kind}")


def face_block(blocks, role):
    """The one block that carries the face-local vector of ``role``."""
    matching = [block for block in blocks if block.group.role is role]
    if len(matching) != 1:
        raise ValueError(
            f"expected exactly one {role.value} group, got {len(matching)}"
        )
    return matching[0]


def extra_face_blocks(blocks):
    """The blocks that append a row of their own to the face-local vectors.

    A layout with any of these couples more across a face than the traction and
    the velocity of one medium, so what the flux operator is made of there is
    not what it is made of elsewhere.
    """
    return [
        block
        for block in blocks
        if block.group.role in (FaceRole.EXTRA_TRACTION, FaceRole.EXTRA_VELOCITY)
    ]


def _selector(blocks, role, extra_role):
    main = face_block(blocks, role)
    extra = [
        block for block in extra_face_blocks(blocks) if block.group.role is extra_role
    ]
    selector = np.zeros((FACE_VECTOR_ROWS + len(extra), total_extent(blocks)))
    for row, quantity in _face_vector_rows(main):
        selector[row, quantity] = 1
    for index, block in enumerate(extra):
        # Only the normal component of an extra group takes part.
        selector[FACE_VECTOR_ROWS + index, block.offset] = 1
    return selector


def traction_selector(blocks):
    """Maps the quantities onto the face-local traction vector."""
    return _selector(blocks, FaceRole.TRACTION, FaceRole.EXTRA_TRACTION)


def velocity_selector(blocks):
    """Maps the quantities onto the face-local velocity vector."""
    return _selector(blocks, FaceRole.VELOCITY, FaceRole.EXTRA_VELOCITY)


def moment_tensor_selector(blocks):
    """Maps a moment tensor onto the stress quantities.

    A stress tensor takes the six entries in Voigt order, a scalar stress
    (i.e. a pressure) the xx entry only. All other quantities, in particular
    the memory variables, stay empty.
    """
    main = [block for block in blocks if block.group.role is FaceRole.TRACTION]
    if len(main) != 1:
        raise ValueError(f"expected exactly one traction group, got {len(main)}")
    stress = main[0]
    selector = np.zeros((total_extent(blocks), 3, 3))
    if stress.group.kind is QuantityKind.SYM_TENSOR2:
        for component, (p, q) in enumerate(VOIGT_ORDER):
            selector[stress.offset + component, "xyz".index(p), "xyz".index(q)] = 1
    elif stress.group.kind is QuantityKind.SCALAR:
        selector[stress.offset, 0, 0] = 1
    else:
        raise ValueError(f"no moment tensor mapping defined for {stress.group.kind}")
    return selector


def role_offset(blocks, role) -> int:
    """Quantity index at which the group with ``role`` starts."""
    for block in blocks:
        if block.group.role is role:
            return block.offset
    raise ValueError(f"no {role.value} group in this layout")


def well_formed(blocks, num_quantities=None):
    """Raises if the blocks cannot describe a usable layout."""
    names = [block.group.name for block in blocks if block.mechanism is None]
    if any(not name for name in names):
        raise ValueError("every group needs a name")
    if len(set(names)) != len(names):
        raise ValueError(f"duplicate group names: {names}")
    for role in (FaceRole.TRACTION, FaceRole.VELOCITY):
        count = sum(1 for block in blocks if block.group.role is role)
        if count > 1:
            raise ValueError(f"at most one {role.value} group, got {count}")
    if num_quantities is not None and total_extent(blocks) != num_quantities:
        raise ValueError(
            f"layout covers {total_extent(blocks)} quantities, expected {num_quantities}"
        )
    return True


_CXX_KIND = {
    QuantityKind.SCALAR: "Scalar",
    QuantityKind.VECTOR: "Vector",
    QuantityKind.SYM_TENSOR2: "SymTensor2",
    QuantityKind.INVARIANT: "Invariant",
}


def emit_header(aderdg, output_dir, key):
    """Writes the layout the codegen used, for the C++ side to check against.

    The two sides declare their groups independently -- the codegen cannot read
    C++ and the material headers are not generated. What this file buys is that
    a disagreement becomes a compile error instead of a wrong rotation matrix.

    The layout is that of the configuration `key`, the C++ type the code of the
    equation is generated for: `seissol::generated::Quantities<key>`.
    """
    import os

    def render(name, blocks):
        kinds = ", ".join(f"QuantityKind::{_CXX_KIND[b.group.kind]}" for b in blocks)
        return (
            f"  static constexpr std::array<QuantityKind, {len(blocks)}> {name}"
            "{" + kinds + "};\n"
        )

    lines = [
        "// Generated by codegen/kernels/quantities.py. Do not edit.",
        "",
        "#pragma once",
        "",
        '#include "WavePropagation/Physics/Quantities.h"',
        "",
        '#include "Config.h"',
        "",
        "#include <array>",
        "#include <cstddef>",
        "#include <string_view>",
        "",
        "namespace seissol::generated {",
        "",
        "using seissol::model::QuantityKind;",
        "",
        "template <typename Cfg>",
        "struct Quantities;",
        "",
        "template <>",
        f"struct Quantities<{key}> {{",
        render("RotationGroupKinds", aderdg.extendedBlocks()),
        render("InverseRotationGroupKinds", aderdg.inverseRotationBlocks()),
        "  /// Groups of the transported quantities, which a ghost rule rotates.",
        render("TransportRotationGroupKinds", aderdg.transportBlocks()),
        "  /// Source rows the space-time predictor factorises separately.",
        f"  static constexpr std::size_t StiffSourceRowCount = "
        f"{len(aderdg.stiffSourceRows())};",
        "  /// Where a face finds what it reads, along the quantity axis of the",
        "  /// transported tensor. A fault names these; for a solver whose flux",
        "  /// is linear they are the offsets in the state, as they always were.",
        f"  static constexpr std::size_t TransportTractionOffset = "
        f"{role_offset(aderdg.transportBlocks(), FaceRole.TRACTION)};",
        f"  static constexpr std::size_t TransportVelocityOffset = "
        f"{role_offset(aderdg.transportBlocks(), FaceRole.VELOCITY)};",
        "  /// Where the strain sits, for a material that writes its rheology in",
        "  /// one. The number of transported quantities where there is none.",
        f"  static constexpr std::size_t TransportStrainOffset = "
        f"{aderdg.transportStrainOffset()};",
        "  /// Which column carries the bound a face scales its dissipation with,",
        "  /// or the number of transported quantities where there is none.",
        f"  static constexpr std::size_t TransportBoundColumn = "
        f"{aderdg.transportBoundColumn()};",
        "  /// Where the groups of the state that carry no flux begin, for a",
        "  /// solver that transports them anyway. Zero where there are none.",
        f"  static constexpr std::size_t TransportInternalOffset = "
        f"{aderdg.transportInternalOffset()};",
        "  /// Quantities a cell couples through, which are the ones its",
        "  /// transported tensor shares with its state.",
        f"  static constexpr std::size_t CoupledQuantities = "
        f"{aderdg.transportStateExtent()};",
        *(
            [
                "  /// Material parameters the kernels read per element, in the",
                "  /// order of the tensor that carries them.",
                "  static constexpr std::array<std::string_view, "
                f"{len(aderdg.materialParameterNames())}> MaterialParameterNames"
                "{"
                + ", ".join(f'"{name}"' for name in aderdg.materialParameterNames())
                + "};",
            ]
            if aderdg.materialParameterNames()
            else []
        ),
        "};",
        "",
        "} // namespace seissol::generated",
        "",
    ]
    write_if_changed(os.path.join(output_dir, "quantities.h"), "\n".join(lines))
