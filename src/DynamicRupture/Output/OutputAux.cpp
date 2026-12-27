// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "OutputAux.h"

#include "Common/Constants.h"
#include "Common/Iterator.h"
#include "DynamicRupture/Output/DataTypes.h"
#include "DynamicRupture/Output/Geometry.h"
#include "GeneratedCode/init.h"
#include "Geometry.h"
#include "Geometry/MeshDefinition.h"
#include "Geometry/MeshTools.h"
#include "Kernels/Precision.h"
#include "Numerical/BasisFunction.h"
#include "Numerical/Transformation.h"
#include "Solver/MultipleSimulations.h"

#include <Eigen/Core>
#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utils/logger.h>
#include <vector>

namespace seissol::dr {

int getElementVertexId(int localSideId, int localFaceVertexId) {
  return MeshTools::FACE2NODES[localSideId][localFaceVertexId];
}

ExtTriangle getReferenceTriangle(int sideIdx) {
  ExtTriangle referenceFace;
  switch (sideIdx) {
  case 0:
    referenceFace.point(0) = {0.0, 0.0, 0.0};
    referenceFace.point(1) = {0.0, 1.0, 0.0};
    referenceFace.point(2) = {1.0, 0.0, 0.0};
    break;
  case 1:
    referenceFace.point(0) = {0.0, 0.0, 0.0};
    referenceFace.point(1) = {1.0, 0.0, 0.0};
    referenceFace.point(2) = {0.0, 0.0, 1.0};
    break;
  case 2:
    referenceFace.point(0) = {0.0, 0.0, 0.0};
    referenceFace.point(1) = {0.0, 0.0, 1.0};
    referenceFace.point(2) = {0.0, 1.0, 0.0};
    break;
  case 3:
    referenceFace.point(0) = {1.0, 0.0, 0.0};
    referenceFace.point(1) = {0.0, 1.0, 0.0};
    referenceFace.point(2) = {0.0, 0.0, 1.0};
    break;
  default:
    logError() << "Unknown Local Side Id. Must be 0, 1, 2 or 3";
  }

  return referenceFace;
}

ExtTriangle getGlobalTriangle(int localSideId,
                              const Element& element,
                              const std::vector<Vertex>& verticesInfo) {
  ExtTriangle triangle{};

  for (int vertexId = 0; vertexId < 3; ++vertexId) {
    const auto elementVertexId = getElementVertexId(localSideId, vertexId);
    const auto globalVertexId = element.vertices[elementVertexId];

    triangle.point(vertexId) = verticesInfo[globalVertexId].coords;
  }
  return triangle;
}

ExtVrtxCoords getMidPointTriangle(const ExtTriangle& triangle) {
  ExtVrtxCoords avgPoint{};
  const auto p0 = triangle.point(0);
  const auto p1 = triangle.point(1);
  const auto p2 = triangle.point(2);
  for (int axis = 0; axis < 3; ++axis) {
    avgPoint.coords[axis] = (p0.coords[axis] + p1.coords[axis] + p2.coords[axis]) / 3.0;
  }
  return avgPoint;
}

ExtVrtxCoords getMidPoint(const ExtVrtxCoords& p1, const ExtVrtxCoords& p2) {
  ExtVrtxCoords midPoint{};
  for (int axis = 0; axis < 3; ++axis) {
    midPoint.coords[axis] = 0.5 * (p1.coords[axis] + p2.coords[axis]);
  }
  return midPoint;
}

TriangleQuadratureData generateTriangleQuadrature() {
  TriangleQuadratureData data{};

  // Generate triangle quadrature points and weights (Factory Method)
  const auto pointsView = init::quadpoints::view::create(init::quadpoints::Values);
  const auto weightsView = init::quadweights::view::create(init::quadweights::Values);

  auto* reshapedPoints = unsafe_reshape<2>((data.points).data());
  for (size_t i = 0; i < seissol::dr::TriangleQuadratureData::Size; ++i) {
    reshapedPoints[i][0] = seissol::multisim::multisimTranspose(pointsView, i, 0);
    reshapedPoints[i][1] = seissol::multisim::multisimTranspose(pointsView, i, 1);
    data.weights[i] = seissol::multisim::multisimWrap(weightsView, 0, i);
  }

  return data;
}

void assignNearestGaussianPoints(ReceiverPoints& geoPoints,
                                 const std::vector<Element>& elements,
                                 const std::vector<Vertex>& vertices) {
  using Position = std::array<double, 3>;
  constexpr auto NumPoints = TriangleQuadratureData::Size;

  auto quadratureData = generateTriangleQuadrature();
  const double (*trianglePoints2D)[2] = unsafe_reshape<2>(quadratureData.points.data());

  for (auto& geoPoint : geoPoints) {
    std::array<const double*, Cell::NumVertices> corners{};
    for (std::size_t vertex = 0; vertex < corners.size(); ++vertex) {
      corners[vertex] = vertices[elements[geoPoint.elementIndex].vertices[vertex]].coords;
    }
    const auto toSpace = [&](const double (&reference)[3]) {
      Position position{};
      transformations::tetrahedronReferenceToGlobal(
          corners[0], corners[1], corners[2], corners[3], reference, position.data());
      return position;
    };
    const auto distance = [](const Position& a, const Position& b) {
      return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
    };

    // The distance is the one in space. The reference face maps to the face by an affine map that
    // is not conformal, and which corner of the face it maps the origin to follows the numbering
    // of the vertices of the cell: the nearest point in the reference face depends on that.
    const auto target = toSpace(geoPoint.reference.coords);
    std::array<Position, NumPoints> positions{};
    std::array<double, NumPoints> distances{};
    for (std::size_t index = 0; index < NumPoints; ++index) {
      double reference[3]{};
      transformations::chiTau2XiEtaZeta(
          geoPoint.localFaceSideId, trianglePoints2D[index], reference);
      positions[index] = toSpace(reference);
      distances[index] = distance(positions[index], target);
    }

    // Of points as near as the nearest, take the first one by its coordinates, which do not depend
    // on the numbering either. The tolerance covers the rounding of the points of the rule, which
    // are in single precision in a build with that.
    const Position origin{corners[0][0], corners[0][1], corners[0][2]};
    double size = 0;
    for (const auto* corner : corners) {
      size = std::max(size, distance(origin, {corner[0], corner[1], corner[2]}));
    }
    const double tolerance = 1e-6 * size;
    const auto comesBefore = [&](const Position& a, const Position& b) {
      for (std::size_t axis = 0; axis < a.size(); ++axis) {
        if (std::abs(a[axis] - b[axis]) > tolerance) {
          return a[axis] < b[axis];
        }
      }
      return false;
    };
    const double shortest = *std::min_element(distances.begin(), distances.end());
    int nearestPoint{-1};
    for (std::size_t index = 0; index < NumPoints; ++index) {
      if (distances[index] <= shortest + tolerance &&
          (nearestPoint < 0 || comesBefore(positions[index], positions[nearestPoint]))) {
        nearestPoint = static_cast<int>(index);
      }
    }
    geoPoint.nearestGpIndex = nearestPoint;
  }
}

int getClosestInternalStroudGp(int nearestGpIndex, int nPoly) {
  // the rule has as many points in each of its two directions
  const int count = nPoly + 2;
  const auto inwards = [&](int index) { return std::clamp(index, 1, count - 2); };
  return inwards(nearestGpIndex / count) * count + inwards(nearestGpIndex % count);
}

void projectPointToFace(ExtVrtxCoords& point,
                        const ExtTriangle& face,
                        const VrtxCoords faceNormal) {
  const auto distance = getDistanceFromPointToFace(point, face, faceNormal);
  const double faceNormalLength = MeshTools::norm(faceNormal);
  const auto adjustedDistance = distance / faceNormalLength;

  for (int i = 0; i < 3; ++i) {
    point.coords[i] += adjustedDistance * faceNormal[i];
  }
}

double getDistanceFromPointToFace(const ExtVrtxCoords& point,
                                  const ExtTriangle& face,
                                  const VrtxCoords faceNormal) {

  VrtxCoords diff{0.0, 0.0, 0.0};
  MeshTools::sub(face.point(0).coords, point.coords, diff);

  // Note: faceNormal may not be precisely a unit vector
  const double faceNormalLength = MeshTools::norm(faceNormal);
  return MeshTools::dot(faceNormal, diff) / faceNormalLength;
}

// (NOTE: only the sign really has a meaning; except maybe for some small tolerance)
// (reason: lack of normalization, probably)
double
    isInsideFace(const ExtVrtxCoords& point, const ExtTriangle& face, const VrtxCoords faceNormal) {

  // view the triangle as an intersection of hyperplanes

  double sidemin = std::numeric_limits<double>::max();
  for (auto [i1, i2] : seissol::common::zip(std::vector{0, 1, 2}, std::vector{1, 2, 0})) {
    const auto& p1 = face.point(i1).coords;
    const auto& p2 = face.point(i2).coords;
    VrtxCoords sidevec{0.0, 0.0, 0.0};
    VrtxCoords hypersupport{0.0, 0.0, 0.0};
    MeshTools::sub(p2, p1, sidevec);
    MeshTools::cross(faceNormal, sidevec, hypersupport);
    const auto sidevalue = MeshTools::dot(hypersupport, p1);
    const auto pointvalue = MeshTools::dot(hypersupport, point.coords);
    const auto containvalue = pointvalue - sidevalue;
    sidemin = std::min(sidemin, containvalue);
  }
  return sidemin;
}

PlusMinusBasisFunctions getPlusMinusBasisFunctions(const VrtxCoords pointCoords,
                                                   const VrtxCoords* plusElementCoords[4],
                                                   const VrtxCoords* minusElementCoords[4]) {

  Eigen::Vector3d point(pointCoords[0], pointCoords[1], pointCoords[2]);

  auto getBasisFunctions = [&point](const VrtxCoords* elementCoords[4]) {
    auto referenceCoords = transformations::tetrahedronGlobalToReference(
        *elementCoords[0], *elementCoords[1], *elementCoords[2], *elementCoords[3], point);
    const basisFunction::SampledBasisFunctions<real> sampler(
        ConvergenceOrder, referenceCoords[0], referenceCoords[1], referenceCoords[2]);
    return sampler.data();
  };

  PlusMinusBasisFunctions basisFunctions{};
  basisFunctions.plusSide = getBasisFunctions(plusElementCoords);
  basisFunctions.minusSide = getBasisFunctions(minusElementCoords);

  return basisFunctions;
}

std::vector<double> getAllVertices(const seissol::dr::ReceiverPoints& receiverPoints) {
  std::vector<double> vertices(3 * (3 * receiverPoints.size()), 0.0);

  for (uint32_t pointIndex{0}; pointIndex < receiverPoints.size(); ++pointIndex) {
    for (std::uint32_t vertexIndex{0}; vertexIndex < ExtTriangle::size(); ++vertexIndex) {
      const auto& triangle = receiverPoints[pointIndex].globalTriangle;
      const auto& point = triangle.point(vertexIndex);

      const size_t globalVertexIndex = 3 * pointIndex + vertexIndex;
      for (std::uint32_t coordIndex{0}; coordIndex < ExtVrtxCoords::size(); ++coordIndex) {
        vertices[3 * globalVertexIndex + coordIndex] = point[coordIndex];
      }
    }
  }
  return vertices;
}

std::vector<unsigned int> getCellConnectivity(const seissol::dr::ReceiverPoints& receiverPoints) {
  std::vector<unsigned int> cells(3 * receiverPoints.size());

  for (uint32_t pointIndex{0}; pointIndex < receiverPoints.size(); ++pointIndex) {
    for (int vertexIndex{0}; vertexIndex < 3; ++vertexIndex) {
      const size_t globalVertexIndex = 3 * pointIndex + vertexIndex;
      cells[globalVertexIndex] = globalVertexIndex;
    }
  }
  return cells;
}
std::vector<unsigned int> getFaultTags(const seissol::dr::ReceiverPoints& receiverPoints) {
  std::vector<unsigned int> faultTags(receiverPoints.size());

  for (uint32_t pointIndex{0}; pointIndex < receiverPoints.size(); ++pointIndex) {
    faultTags[pointIndex] = receiverPoints[pointIndex].faultTag;
  }
  return faultTags;
}

real computeTriangleArea(ExtTriangle& triangle) {
  const auto p0 = triangle.point(0).getAsEigen3LibVector();
  const auto p1 = triangle.point(1).getAsEigen3LibVector();
  const auto p2 = triangle.point(2).getAsEigen3LibVector();

  const auto vector1 = p1 - p0;
  const auto vector2 = p2 - p0;
  const auto normal = vector1.cross(vector2);
  return 0.5 * normal.norm();
}
} // namespace seissol::dr
