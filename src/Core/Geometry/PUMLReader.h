// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Sebastian Rettenberger

#ifndef SEISSOL_SRC_CORE_GEOMETRY_PUMLREADER_H_
#define SEISSOL_SRC_CORE_GEOMETRY_PUMLREADER_H_

#include "Core/Geometry/FaceMap.h"
#include "Core/Parallel/MPI.h"
#include "MeshReader.h"
#include "Simulation/Parameters/MeshParameters.h"

#include <PUML/PUML.h>
#include <PUML/Topology.h>
#include <array>
#include <cstdint>
#include <vector>

namespace seissol::initializer {
class Clustering;
struct ClusteringResult;
class VertexWeightModel;
} // namespace seissol::initializer

namespace seissol::geometry {
constexpr PUML::TopoType PumlTopology = PUML::TETRAHEDRON;
using PumlMesh = PUML::PUML<PumlTopology>;

inline uint32_t decodeBoundary(const void* data,
                               size_t cell,
                               uint8_t face,
                               seissol::initializer::parameters::BoundaryFormat format) {
  if (format == seissol::initializer::parameters::BoundaryFormat::I32) {
    const auto* dataCasted = reinterpret_cast<const uint32_t*>(data);
    return (dataCasted[cell] >> (8 * face)) & 0xff;
  } else if (format == seissol::initializer::parameters::BoundaryFormat::I64) {
    const auto* dataCasted = reinterpret_cast<const uint64_t*>(data);
    return (dataCasted[cell] >> (16 * face)) & 0xffff;
  } else if (format == seissol::initializer::parameters::BoundaryFormat::I32x4) {
    const auto* dataCasted = reinterpret_cast<const int*>(data);
    return dataCasted[cell * Cell::NumFaces + face];
  } else {
    logError() << "Unknown boundary format:" << static_cast<uint32_t>(format);
    return 0;
  }
}

/// The local vertex order of a cell: entry k is the slot, in the vertex list of the cell as the
/// mesh file gives it, of the vertex that SeisSol uses as local vertex k.
using VertexOrder = std::array<std::uint8_t, Cell::NumVertices>;

/**
 * The canonical local vertex order of every local cell of the two meshes, which have to
 * correspond cell by cell and slot by slot (as they do from reading until getMesh(),
 * partitioning included). It needs no communication: the sort key is the global vertex id from
 * the file.
 */
std::vector<VertexOrder> canonicalVertexOrders(const PumlMesh& meshTopology,
                                               const PumlMesh& meshGeometry);

class PUMLReader : public seissol::geometry::MeshReader {
  public:
  PUMLReader(const std::string& meshFile,
             const std::string& partitioningLib,
             const seissol::FaceMap& faceMap,
             seissol::initializer::parameters::BoundaryFormat boundaryFormat =
                 seissol::initializer::parameters::BoundaryFormat::I32,
             seissol::initializer::parameters::TopologyFormat topologyFormat =
                 seissol::initializer::parameters::TopologyFormat::Geometric,
             initializer::Clustering* clustering = nullptr,
             initializer::VertexWeightModel* weightModel = nullptr,
             double tpwgt = 1.0);

  bool inlineTimestepCompute() const override;
  bool inlineClusterCompute() const override;

  private:
  /**
   * Read the mesh
   */
  static void read(PumlMesh& meshTopology,
                   const std::string& file,
                   bool topology,
                   seissol::initializer::parameters::BoundaryFormat boundaryFormat);

  /**
   * Create the partitioning
   */
  static void partition(PumlMesh& meshTopology,
                        PumlMesh& meshGeometry,
                        const initializer::ClusteringResult* clustering,
                        const std::vector<VertexOrder>& vertexOrders,
                        initializer::VertexWeightModel* weightModel,
                        double tpwgt,
                        const std::string& partitioningLib);
  /**
   * Generate the PUML data structure
   */
  static void generatePUML(PumlMesh& meshTopology, PumlMesh& meshGeometry);

  /**
   * Get the mesh
   */
  void getMesh(const PumlMesh& meshTopology,
               const PumlMesh& meshGeometry,
               const FaceMap& faceMap,
               seissol::initializer::parameters::BoundaryFormat boundaryFormat);

  void addMPINeighor(const PumlMesh& meshTopology,
                     int rank,
                     const std::vector<unsigned int>& faces,
                     const std::vector<std::array<std::uint8_t, Cell::NumFaces>>& pumlFaceMaps);
};

} // namespace seissol::geometry

#endif // SEISSOL_SRC_CORE_GEOMETRY_PUMLREADER_H_
