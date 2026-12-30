// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_CORE_MEMORY_LTSSETUP_H_
#define SEISSOL_SRC_CORE_MEMORY_LTSSETUP_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Literals.h"

#include <cassert>
#include <cstdint>
#include <optional>

namespace seissol {

/**
  All possible buffer types a cell writes on a face between ADER-DG prediction and correction, for
  the neighbour across that face, and that are MPI-transferred where the neighbour is on another
  rank. Each is a face trace: what the predictor gave the cell, restricted to the face, in the face
  basis.
  */
enum class BufferType : int8_t {
  /// the trace of the time integral, over one step only (GTS-like, e.g. for clusterLocal ==
  /// clusterNeighbor)
  StepIntegrals = 0,

  /// the traces of the time derivatives, the full time evolution on the face (for DR, and for
  /// clusterLocal > clusterNeighbor where the neighbor takes more than MaxSubsteps steps at once)
  Derivatives = 1,

  /// the trace of the time integral, accumulated over multiple timesteps (for clusterLocal <
  /// clusterNeighbor)
  AccumulatedIntegrals = 2,

  /// the traces of the time integral over each of the steps the neighbor takes within one of this
  /// cell, one after the other (for clusterLocal > clusterNeighbor)
  SubstepIntegrals = 3,
};

constexpr static std::uint32_t BufferCount = 4;
constexpr static std::uint32_t BufferCountBits = 3;

static_assert(1_U32 << BufferCountBits > BufferCount,
              "BufferCountBits leaves no value for a face without a buffer.");

/// Up to how many steps of a neighbor a cell writes the integrals over each of them for
/// (BufferType::SubstepIntegrals). These take a face trace per step; the traces of the time
/// derivatives take (order + 2) / 3 of them, for any number of steps.
constexpr static std::uint32_t MaxSubsteps = 4;

/**
  Encapsules LTS-relevant data per face: what the neighbour across a face writes there for this
  cell, whether it runs at the same time step, and what this cell writes there for the neighbour.
  And for the cell: over how many steps it, or a neighbour, writes integrals apart from each other.
 */
class LtsSetup {
  private:
  constexpr static std::uint32_t IndexNeighborBuffer = 0;
  constexpr static std::uint32_t IndexNeighborGTSRelation = BufferCountBits * Cell::NumFaces;
  constexpr static std::uint32_t IndexFaceBuffer = IndexNeighborGTSRelation + Cell::NumFaces;
  constexpr static std::uint32_t IndexSubsteps = IndexFaceBuffer + BufferCountBits * Cell::NumFaces;
  /// the counts of the steps are stored less one
  constexpr static std::uint32_t SubstepBits = 2;
  static_assert(MaxSubsteps <= (1_U32 << SubstepBits));
  constexpr static std::uint32_t IndexNeighborSubsteps = IndexSubsteps + SubstepBits;
  constexpr static std::uint32_t CountIndex = IndexNeighborSubsteps + SubstepBits;
  /// the value of the bits of a face buffer where the cell writes none
  constexpr static std::uint32_t NoFaceBuffer = (1_U32 << BufferCountBits) - 1;

  public:
  using BitmapType = std::uint32_t;
  static_assert(CountIndex <= sizeof(BitmapType) * 8, "Capacity of the LtsSetup exceeded");

  constexpr LtsSetup() {
    for (std::uint32_t face = 0; face < Cell::NumFaces; ++face) {
      setFaceBuffer(face, std::nullopt);
    }
  }

  explicit constexpr LtsSetup(BitmapType data) : data_(data) {}

  constexpr auto setNeighborBuffer(std::uint32_t face, BufferType type) -> LtsSetup& {
    assert(face < Cell::NumFaces);
    return setBits(face * BufferCountBits + IndexNeighborBuffer,
                   static_cast<std::uint32_t>(type),
                   BufferCountBits);
  }

  /**
    Return the BufferType that is supplied from this face neighbor.
   */
  [[nodiscard]] constexpr auto neighborBuffer(std::uint32_t face) const -> BufferType {
    assert(face < Cell::NumFaces);
    return static_cast<BufferType>(
        getBits(face * BufferCountBits + IndexNeighborBuffer, BufferCountBits));
  }

  constexpr auto setNeighborGTSRelation(std::uint32_t face, bool gts) -> LtsSetup& {
    assert(face < Cell::NumFaces);
    return set(face + IndexNeighborGTSRelation, gts);
  }

  /**
    Iff true, we have the same timestep as our neighbor over `face`.
   */
  [[nodiscard]] constexpr auto neighborGTSRelation(std::uint32_t face) const -> bool {
    assert(face < Cell::NumFaces);
    return test(face + IndexNeighborGTSRelation);
  }

  constexpr auto setFaceBuffer(std::uint32_t face, std::optional<BufferType> type) -> LtsSetup& {
    assert(face < Cell::NumFaces);
    return setBits(face * BufferCountBits + IndexFaceBuffer,
                   type.has_value() ? static_cast<std::uint32_t>(type.value()) : NoFaceBuffer,
                   BufferCountBits);
  }

  /**
    The BufferType this cell writes on `face` for the neighbor across it, or none where nothing
    reads it there.
   */
  [[nodiscard]] constexpr auto faceBuffer(std::uint32_t face) const -> std::optional<BufferType> {
    assert(face < Cell::NumFaces);
    const auto bits = getBits(face * BufferCountBits + IndexFaceBuffer, BufferCountBits);
    if (bits == NoFaceBuffer) {
      return std::nullopt;
    }
    return static_cast<BufferType>(bits);
  }

  /**
    True, iff this cell writes the given buffer type on at least one of its faces.
   */
  [[nodiscard]] constexpr auto hasBuffer(BufferType type) const -> bool {
    for (std::uint32_t face = 0; face < Cell::NumFaces; ++face) {
      if (faceBuffer(face) == type) {
        return true;
      }
    }
    return false;
  }

  [[nodiscard]] constexpr auto hasAnyBuffer() const -> bool {
    for (std::uint32_t face = 0; face < Cell::NumFaces; ++face) {
      if (faceBuffer(face).has_value()) {
        return true;
      }
    }
    return false;
  }

  /**
    How many steps a neighbor takes within one of this cell, where this cell writes the integrals
    over each of them (BufferType::SubstepIntegrals); one if it does so on none of its faces.
   */
  [[nodiscard]] constexpr auto substeps() const -> std::uint32_t {
    return getBits(IndexSubsteps, SubstepBits) + 1;
  }

  constexpr auto setSubsteps(std::uint32_t count) -> LtsSetup& {
    assert(count >= 1 && count <= MaxSubsteps);
    return setBits(IndexSubsteps, count - 1, SubstepBits);
  }

  /**
    How many steps this cell takes within one of a neighbor that writes the integrals over each of
    them for it; one if none does.
   */
  [[nodiscard]] constexpr auto neighborSubsteps() const -> std::uint32_t {
    return getBits(IndexNeighborSubsteps, SubstepBits) + 1;
  }

  constexpr auto setNeighborSubsteps(std::uint32_t count) -> LtsSetup& {
    assert(count >= 1 && count <= MaxSubsteps);
    return setBits(IndexNeighborSubsteps, count - 1, SubstepBits);
  }

  /**
    Which of the traces that the neighbor across `face` writes there, one after the other, is the
    one over the step of this cell: the one numbered `substep`, by the steps of this cell within
    that of the neighbor, where it writes one for each of them, else the only one.
   */
  [[nodiscard]] constexpr auto neighborTraceIndex(std::uint32_t face, std::size_t substep) const
      -> std::size_t {
    if (neighborBuffer(face) != BufferType::SubstepIntegrals) {
      return 0;
    }
    assert(substep < neighborSubsteps());
    return substep;
  }

  [[nodiscard]] constexpr auto test(std::uint32_t index) const -> bool {
    return (data_ & (1_U32 << index)) != 0;
  }

  constexpr auto set(std::uint32_t index, bool value) -> LtsSetup& {
    if (value) {
      data_ |= 1_U32 << index;
    } else {
      data_ &= ~(1_U32 << index);
    }
    return *this;
  }

  [[nodiscard]] constexpr auto getBits(std::uint32_t index, std::uint32_t size) const
      -> std::uint32_t {
    const auto mask = (1_U32 << size) - 1;
    return (data_ >> index) & mask;
  }

  constexpr auto setBits(std::uint32_t index, std::uint32_t bits, std::uint32_t size) -> LtsSetup& {
    const auto mask = (1_U32 << size) - 1;
    data_ &= ~(mask << index);
    data_ |= (bits & mask) << index;
    return *this;
  }

  [[nodiscard]] constexpr auto unwrap() const -> BitmapType { return data_; }

  private:
  BitmapType data_{0};
};

} // namespace seissol
#endif // SEISSOL_SRC_CORE_MEMORY_LTSSETUP_H_
