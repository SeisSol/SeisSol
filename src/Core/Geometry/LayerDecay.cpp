// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "LayerDecay.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/AbsorbingLayer.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Geometry/Post.h"
#include "Core/Geometry/TriangleTree.h"
#include "Core/Parallel/MPI.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <utility>
#include <vector>

namespace seissol::geometry {

namespace {

using initializer::parameters::AbsorbingLayer;
using initializer::parameters::AbsorbingLayerParameters;

/// What rounding may do to a length, as a share of the thickness of a layer: which vertices are in
/// the layer must not go by the last bits of their distances.
constexpr double Rounding = 1e-9;

/// A face with a layer in the mesh, on its way to a rank with vertices close to it.
struct LayerFace {
  int rank{};
  std::uint32_t tag{};
  std::array<CoordinateT, Face::NumVertices> corners{};
};

/// A layer in the mesh, and the faces that have it.
struct LayerInMesh {
  AbsorbingLayer layer;
  TriangleTree faces;
};

Eigen::Vector3d vectorOf(const CoordinateT& xyz) { return {xyz[0], xyz[1], xyz[2]}; }

Eigen::AlignedBox3d boxOf(const LayerFace& face) {
  Eigen::AlignedBox3d box;
  for (const auto& corner : face.corners) {
    box.extend(vectorOf(corner));
  }
  return box;
}

/// The faces of this rank with a layer in the mesh in which the waves decay.
std::vector<LayerFace> facesOf(const MeshReader& mesh, const AbsorbingLayerParameters& layers) {
  const auto& vertices = mesh.getVertices();
  std::vector<LayerFace> faces;
  for (const auto& element : mesh.getElements()) {
    for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
      if (element.boundaries[side] != FaceType::Outflow) {
        continue;
      }
      LayerFace face{.rank = Mpi::mpi.rank(),
                     .tag = static_cast<std::uint32_t>(element.faultTags[side]),
                     .corners = {}};
      const auto layer = layers.at(face.tag);
      if (layer.damps() && !layer.extruded()) {
        for (std::size_t i = 0; i < Face::NumVertices; ++i) {
          face.corners[i] = vertices[element.vertices[MeshTools::FACE2NODES[side][i]]].coords;
        }
        faces.push_back(face);
      }
    }
  }
  return faces;
}

/// The boxes around the vertices of each rank. Collective.
std::vector<Eigen::AlignedBox3d> boxesOfRanks(const MeshReader& mesh) {
  Eigen::AlignedBox3d mine;
  for (const auto& vertex : mesh.getVertices()) {
    mine.extend(vectorOf(vertex.coords));
  }
  std::vector<Eigen::AlignedBox3d> boxes(Mpi::mpi.size());
  for (Eigen::Index d = 0; d < mine.dim(); ++d) {
    const auto lower = Mpi::mpi.allgather(mine.min()(d));
    const auto upper = Mpi::mpi.allgather(mine.max()(d));
    for (std::size_t rank = 0; rank < boxes.size(); ++rank) {
      boxes[rank].min()(d) = lower[rank];
      boxes[rank].max()(d) = upper[rank];
    }
  }
  return boxes;
}

/// The layers in the mesh, with all of the faces that vertices of this rank are in the layer of.
/// Collective.
std::vector<LayerInMesh> layersInMesh(const MeshReader& mesh,
                                      const AbsorbingLayerParameters& layers) {
  const auto mine = facesOf(mesh, layers);
  const auto boxes = boxesOfRanks(mesh);
  const auto isNear = [&](const Eigen::AlignedBox3d& box, double thickness, int rank) {
    return box.exteriorDistance(boxes[rank]) <= (1 + Rounding) * thickness;
  };

  // the ranks that may be close to any of the faces, and among these those that are to each
  Eigen::AlignedBox3d around;
  double thickest = 0;
  for (const auto& face : mine) {
    around.extend(boxOf(face));
    thickest = std::max(thickest, layers.at(face.tag).thickness);
  }
  std::vector<int> ranks;
  for (int rank = 0; rank < Mpi::mpi.size(); ++rank) {
    if (isNear(around, thickest, rank)) {
      ranks.push_back(rank);
    }
  }
  std::vector<LayerFace> sent;
  for (auto face : mine) {
    const auto box = boxOf(face);
    const auto thickness = layers.at(face.tag).thickness;
    for (const auto rank : ranks) {
      if (isNear(box, thickness, rank)) {
        face.rank = rank;
        sent.push_back(face);
      }
    }
  }
  const Post<LayerFace> post(sent, [](const LayerFace& face) { return face.rank; });

  // the faces of all tags with the same layer have one
  std::map<std::pair<double, double>, std::vector<Triangle>> faces;
  for (const auto& face : post.received()) {
    const auto layer = layers.at(face.tag);
    faces[{layer.thickness, layer.strength}].push_back(
        {vectorOf(face.corners[0]), vectorOf(face.corners[1]), vectorOf(face.corners[2])});
  }
  std::vector<LayerInMesh> result;
  result.reserve(faces.size());
  for (auto& [settings, triangles] : faces) {
    result.push_back(
        {.layer = {.thickness = settings.first, .strength = settings.second, .extrude = false},
         .faces = TriangleTree(std::move(triangles))});
  }
  return result;
}

} // namespace

std::vector<double> layerDecays(const MeshReader& mesh, const AbsorbingLayerParameters& layers) {
  const auto& vertices = mesh.getVertices();
  std::vector<double> atVertices(vertices.size(), 0);
  const auto inMesh = layersInMesh(mesh, layers);
#pragma omp parallel for schedule(dynamic, 256)
  for (std::size_t i = 0; i < vertices.size(); ++i) {
    for (const auto& entry : inMesh) {
      const auto& layer = entry.layer;
      const auto distance = entry.faces.distance(vectorOf(vertices[i].coords), layer.thickness);
      const auto depth = 1 - distance / layer.thickness;
      if (depth > Rounding) {
        atVertices[i] = std::max(atVertices[i], layer.decay(depth));
      }
    }
  }

  const auto& elements = mesh.getElements();
  std::vector<double> decays(elements.size() * Cell::NumVertices);
  for (std::size_t cell = 0; cell < elements.size(); ++cell) {
    const auto& element = elements[cell];
    const auto layer = mesh.layerOf(element, layers);
    for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
      auto& decay = decays[cell * Cell::NumVertices + i];
      decay = atVertices[element.vertices[i]];
      if (layer.has_value() && layer->damps()) {
        const auto& extruded = mesh.getExtrudedCells()[element.extruded.value()];
        decay = std::max(decay, layer->decay(extruded.depths[i]));
      }
    }
  }
  return decays;
}

} // namespace seissol::geometry
