// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_ROCKSTRESS_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_ROCKSTRESS_H_

#include "Core/Geometry/MeshReader.h"
#include "WavePropagation/Setup/CellStresses.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <string>
#include <vector>

namespace seissol::dr::initializer {

/**
 * The initial stress of the rock at the faults, as the pre-run for the equilibrium found it: the
 * mean of the cells on both sides of a face, whose stresses are the same up to the error of the
 * discretization only.
 */
class RockStress {
  public:
  /// For all faces of the faults of `mesh`, from the file `file` (see
  /// seissol::initializer::readCellStresses()). Collective.
  RockStress(const std::string& file, const geometry::MeshReader& mesh);

  /// s_xx, s_yy, s_zz, s_xy, s_yz and s_xz at the point `place` of the face `face` of the faults of
  /// the mesh, as the cell on its plus side has it (see seissol::initializer::FaultFacePlace); a
  /// tension is positive.
  [[nodiscard]] std::array<double, seissol::initializer::CellStresses::Components>
      at(std::size_t face, const Eigen::Vector3d& place) const;

  private:
  /// The cell on a side of a face.
  struct Side {
    /// its position in `stresses_`
    std::size_t cell{0};
    /// from where the cell on the plus side has the face to where this cell has it: they are apart
    /// in a periodic mesh
    Eigen::Vector3d shift{Eigen::Vector3d::Zero()};
  };

  /// both sides of each face
  std::vector<std::array<Side, 2>> sides_;
  seissol::initializer::CellStresses stresses_;
};

} // namespace seissol::dr::initializer

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_ROCKSTRESS_H_
