// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_FACEPATCH_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_FACEPATCH_H_

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/CompactOptional.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <utility>
#include <vector>

namespace seissol::dr {

/// A cell of a FacePatch.
struct PatchCell {
  /// the corners as columns
  Eigen::Matrix<double, Cell::Dim, Cell::NumVertices> corners;
  /// the numbers of the corners within the patch
  std::array<std::size_t, Cell::NumVertices> vertices{};
  /// for each side, the place of the cell behind it in the patch; empty if that is no part of it
  std::array<OptionalSize, Cell::NumFaces> neighbors;
  /// the sides on which these cells have the faces
  std::array<std::int8_t, Cell::NumFaces> neighborSides{};
  /// whether the sides lie on a fault
  std::array<bool, Cell::NumFaces> onFault{};
  /// the side whose face has the stress fields of the cell (see LTSWeakSymmetry), if it has them
  std::optional<std::uint8_t> sideOfFields;
};

/// The cells that have a corner in common with a face of a fault, side by side also where the mesh
/// is periodic. They are the same in the same order on all ranks that have the face.
struct FacePatch {
  /// the cell on the plus side of the face comes first
  std::vector<PatchCell> cells;
  /// the side of that cell on which the face lies
  std::size_t side{};
};

/// Makes the fault around the face of `patch` a plane one: moves the corners of the faces that
/// belong to the same sheet of it along the normal of the face into its plane. The sheet goes on
/// over an edge where the fault does not branch. False if it branches at the face itself, or if a
/// cell would lose most of its volume; `patch` is of no use then.
[[nodiscard]] bool flatten(FacePatch& patch);

/// Gathers the cells around the faces of the faults of a mesh, also from other ranks.
class FacePatches {
  public:
  /// Fetches the cells of other ranks that the faces of this rank need. Collective.
  explicit FacePatches(const geometry::MeshReader& mesh);

  /// The cells around the face with the place `face` in MeshReader::getFault().
  [[nodiscard]] FacePatch of(std::size_t face) const;

  private:
  /// a cell: its rank, and its place in MeshReader::getElements() there; a negative rank for none
  using Address = std::pair<int, std::size_t>;

  /// what a rank has to know of a cell
  struct CellRecord {
    std::array<CoordinateT, Cell::NumVertices> corners{};
    std::array<int, Cell::NumFaces> neighborRanks{};
    std::array<std::size_t, Cell::NumFaces> neighborCells{};
    std::array<std::int8_t, Cell::NumFaces> neighborSides{};
    std::array<FaceType, Cell::NumFaces> faceTypes{};
  };

  [[nodiscard]] CellRecord recordOf(std::size_t cell) const;

  /// The record of a cell on any rank; none if it has not been fetched.
  [[nodiscard]] std::optional<CellRecord> find(const Address& address) const;

  /// The cells around a face, as far as they are known; adds the others to `missing`.
  [[nodiscard]] FacePatch gather(std::size_t face, std::vector<Address>& missing) const;

  const geometry::MeshReader& mesh_;
  /// the cells of other ranks
  std::map<Address, CellRecord> fetched_;
};

} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_FACEPATCH_H_
