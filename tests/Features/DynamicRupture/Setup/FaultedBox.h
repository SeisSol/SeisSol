// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_FAULTEDBOX_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_FAULTEDBOX_H_

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/BoxMesh.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/FaultOrientation.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Geometry/PUMLReader.h"
#include "Core/Parallel/MPI.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>

namespace seissol::unit_test {

/// A box of cubes, each of them cut into six tetrahedra, with faults inside, and with its vertices
/// moved. Every rank holds a slab along x.
class FaultedBox : public geometry::MeshReader {
  public:
  /// Whether a face between two cells is on a fault, by its center before the vertices are moved.
  using OnFault = std::function<bool(const Eigen::Vector3d& center)>;
  /// Where a vertex goes.
  using Move = std::function<Eigen::Vector3d(const Eigen::Vector3d& vertex)>;

  /// The plus side of the faults is the one towards `reference`.
  FaultedBox(const geometry::BoxMeshSpec& spec,
             const OnFault& onFault,
             const Move& move,
             const CoordinateT& reference) {
    const auto faceMap = defaultFaceMap();
    const auto reader = geometry::readBoxMesh(spec, faceMap);
    const auto cells = reader->geometryMesh().numOriginalCells();
    const std::vector<std::uint64_t> weights(cells, 1);
    const std::vector<std::size_t> clusterIds(cells, 0);
    const std::vector<double> timesteps(cells, 1.0);
    reader->partition(geometry::PUMLReader::Partitioning{.vertexWeights = weights.data(),
                                                         .weightsPerVertex = 1,
                                                         .imbalance = 0.05,
                                                         .clusterIds = clusterIds.data(),
                                                         .timesteps = timesteps.data()},
                      "None",
                      1.0);
    elements_ = reader->getElements();
    vertices_ = reader->getVertices();
    mpiNeighbors_ = reader->getMPINeighbors();

    for (auto& element : elements_) {
      for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
        CoordinateT center;
        MeshTools::center(element, static_cast<int>(side), vertices_, center);
        const bool inside =
            element.neighbors[side].hasValue() || element.neighborRanks[side] != Mpi::mpi.rank();
        if (inside && onFault(Eigen::Vector3d(center.data()))) {
          element.boundaries[side] = FaceType::DynamicRupture;
        }
      }
    }
    for (auto& vertex : vertices_) {
      Eigen::Vector3d::Map(vertex.coords.data()) = move(Eigen::Vector3d(vertex.coords.data()));
    }
    exchangeGhostlayerMetadata();
    linearizeGhostlayer();
    extractFaultInformation(reference, initializer::parameters::RefPointMethod::Point);
  }
};

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_FAULTEDBOX_H_
