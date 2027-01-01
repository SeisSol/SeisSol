// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "OutputAux.h"

#include "Config.h"
#include "Core/Common/Constants.h"
#include "Core/Common/InputAux.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Transformation.h"
#include "Features/DynamicRupture/Output/DataTypes.h"
#include "Features/DynamicRupture/Output/Geometry.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "Geometry.h"

#include <Eigen/Core>
#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include <yateto.h>

namespace {
double distance(const double v1[2], const double v2[2]) {
  const Eigen::Vector2d vector1(v1[0], v1[1]);
  const Eigen::Vector2d vector2(v2[0], v2[1]);
  return (vector1 - vector2).norm();
}

/// turns the six components of a stress in the frame `from`, i.e. along its normal and tangents,
/// into the ones in the frame `to`; column-major
std::array<double, 36> stressBetweenFrames(const seissol::dr::FaultDirections& from,
                                           const seissol::dr::FaultDirections& to) {
  using RotationMatrixViewT = yateto::DenseTensorView<2, double, unsigned>;
  std::array<double, 36> toGlobal{};
  std::array<double, 36> fromGlobal{};
  RotationMatrixViewT toGlobalView(toGlobal.data(), {6, 6});
  RotationMatrixViewT fromGlobalView(fromGlobal.data(), {6, 6});
  seissol::transformations::symmetricTensor2RotationMatrix(
      from.faceNormal, from.tangent1, from.tangent2, toGlobalView, 0, 0);
  seissol::transformations::inverseSymmetricTensor2RotationMatrix(
      to.faceNormal, to.tangent1, to.tangent2, fromGlobalView, 0, 0);
  std::array<double, 36> composed{};
  for (std::size_t column = 0; column < 6; ++column) {
    for (std::size_t row = 0; row < 6; ++row) {
      double entry = 0;
      for (std::size_t k = 0; k < 6; ++k) {
        entry += fromGlobalView(row, k) * toGlobalView(k, column);
      }
      composed[row + 6 * column] = entry;
    }
  }
  return composed;
}
} // namespace

namespace seissol::dr {

int getElementVertexId(int localSideId, int localFaceVertexId) {
  return MeshTools::FACE2NODES[localSideId][localFaceVertexId];
}

ExtTriangle toExtTriangle(const geometry::FaceTransform& face) {
  const auto corners = face.vertices();
  ExtTriangle triangle{};
  for (std::size_t vertex = 0; vertex < Face::NumVertices; ++vertex) {
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      triangle.point(vertex)[d] = corners[vertex](d);
    }
  }
  return triangle;
}

ExtTriangle getReferenceTriangle(std::size_t sideIdx) {
  const geometry::ReferenceFaceMap map(sideIdx);
  ExtTriangle triangle{};
  const std::array<geometry::ReferenceFaceMap::FaceVectorT, Face::NumVertices> corners{
      geometry::ReferenceFaceMap::FaceVectorT(0.0, 0.0),
      geometry::ReferenceFaceMap::FaceVectorT(1.0, 0.0),
      geometry::ReferenceFaceMap::FaceVectorT(0.0, 1.0)};
  for (std::size_t vertex = 0; vertex < Face::NumVertices; ++vertex) {
    const auto point = map.faceToCell(corners[vertex]);
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      triangle.point(vertex)[d] = point(d);
    }
  }
  return triangle;
}

CoordinateT getMidPointTriangle(const ExtTriangle& triangle) {
  CoordinateT avgPoint{};
  const auto p0 = triangle.point(0);
  const auto p1 = triangle.point(1);
  const auto p2 = triangle.point(2);
  for (std::size_t axis = 0; axis < Cell::Dim; ++axis) {
    avgPoint[axis] = (p0[axis] + p1[axis] + p2[axis]) / 3.0;
  }
  return avgPoint;
}

CoordinateT getTrianglePointByCoords(const ExtTriangle& triangle,
                                     const std::array<double, 2>& point) {
  CoordinateT avgPoint{};
  const auto& p0 = triangle.point(0);
  const auto& p1 = triangle.point(1);
  const auto& p2 = triangle.point(2);

  // barycentric coordinates
  const auto w0 = 1 - point[0] - point[1];
  const auto w1 = point[0];
  const auto w2 = point[1];
  for (std::size_t axis = 0; axis < Cell::Dim; ++axis) {
    avgPoint[axis] = w0 * p0[axis] + w1 * p1[axis] + w2 * p2[axis];
  }
  return avgPoint;
}

CoordinateT getMidPoint(const CoordinateT& p1, const CoordinateT& p2) {
  CoordinateT midPoint{};
  for (std::size_t axis = 0; axis < Cell::Dim; ++axis) {
    midPoint[axis] = 0.5 * (p1[axis] + p2[axis]);
  }
  return midPoint;
}

template <typename Cfg>
TriangleQuadratureData<Cfg> generateTriangleQuadrature() {
  TriangleQuadratureData<Cfg> data{};

  // the copies of the rule in double precision, which the configuration has whatever its precision
  static_assert(tensor::quadpointsF64<Cfg>::Shape[0] == TriangleQuadratureData<Cfg>::Size);
  static_assert(tensor::quadweightsF64<Cfg>::Shape[0] == TriangleQuadratureData<Cfg>::Size);
  const auto pointsView = init::quadpointsF64<Cfg>::view::create(init::quadpointsF64<Cfg>::Values);
  const auto weightsView =
      init::quadweightsF64<Cfg>::view::create(init::quadweightsF64<Cfg>::Values);

  auto* reshapedPoints = unsafeReshape<2>(data.points.data());
  for (size_t i = 0; i < seissol::dr::TriangleQuadratureData<Cfg>::Size; ++i) {
    reshapedPoints[i][0] = pointsView(i, 0);
    reshapedPoints[i][1] = pointsView(i, 1);
    data.weights[i] = weightsView(i);
  }

  return data;
}

std::pair<int, double> getNearestFacePoint(const double targetPoint[2],
                                           const double (*facePoints)[2],
                                           std::size_t numFacePoints) {

  int nearestPoint{-1};
  double shortestDistance = std::numeric_limits<double>::max();

  for (std::size_t index = 0; index < numFacePoints; ++index) {
    const double nextPoint[2] = {facePoints[index][0], facePoints[index][1]};

    const auto currentDistance = distance(targetPoint, nextPoint);
    if (shortestDistance > currentDistance) {
      shortestDistance = currentDistance;
      nearestPoint = static_cast<int>(index);
    }
  }
  return std::make_pair(nearestPoint, shortestDistance);
}

template <typename Cfg>
void assignNearestGaussianPoint(Receiver& geoPoint, const geometry::CellTransform& transform) {
  static auto quadratureData = generateTriangleQuadrature<Cfg>();
  const double (*trianglePoints2D)[2] = unsafeReshape<2>(quadratureData.points.data());

  // The distance is the one in space. The reference face maps to the face by an affine map that
  // is not conformal, and which corner of the face it maps the origin to follows the numbering of
  // the vertices of the cell (see PUMLReader's canonicalVertexOrder): the point nearest to the
  // receiver in the reference face would depend on that numbering, even where the points of a
  // fully symmetric rule are the same in space. The points are in double precision also where the
  // configuration computes in single precision: rounded to it, points that are as near would come
  // out nearer or farther by the rounding, which would then choose among them in place of the rule
  // below, and single precision would take other points than double precision.
  const geometry::ReferenceFaceMap faceMap(geoPoint.localFaceSideId.value());
  const auto target =
      transform.refToSpace(geometry::CellTransform::VectorEigenT(geoPoint.reference.data()));

  int nearestPoint = -1;
  double shortestDistance = std::numeric_limits<double>::max();
  geometry::CellTransform::VectorEigenT nearestPosition;
  for (std::size_t index = 0; index < seissol::dr::TriangleQuadratureData<Cfg>::Size; ++index) {
    const auto position =
        transform.refToSpace(faceMap.faceToCell(geometry::ReferenceFaceMap::FaceVectorT(
            trianglePoints2D[index][0], trianglePoints2D[index][1])));
    const double distance = (position - target).norm();
    // of points that are as near, the one first by its coordinates, which the numbering of the
    // vertices does not change either
    const double tolerance = 1e-12 * std::max(distance, shortestDistance);
    const bool nearer = distance < shortestDistance - tolerance;
    const bool asNear = !nearer && distance <= shortestDistance + tolerance;
    if (nearestPoint < 0 || nearer ||
        (asNear && std::tie(position(0), position(1), position(2)) <
                       std::tie(nearestPosition(0), nearestPosition(1), nearestPosition(2)))) {
      nearestPoint = static_cast<int>(index);
      shortestDistance = std::min(distance, shortestDistance);
      nearestPosition = position;
    }
  }
  geoPoint.nearestGpIndex = nearestPoint;
}

int getClosestInternalStroudGp(int nearestGpIndex, int nPoly) {
  // the rule has as many points in each of its two directions
  const int count = nPoly + 2;
  const auto inwards = [&](int index) { return std::clamp(index, 1, count - 2); };
  return inwards(nearestGpIndex / count) * count + inwards(nearestGpIndex % count);
}

void projectPointToFace(CoordinateT& point,
                        const ExtTriangle& face,
                        const CoordinateT& faceNormal) {
  const auto distance = getDistanceFromPointToFace(point, face, faceNormal);
  const double faceNormalLength = MeshTools::norm(faceNormal);
  const auto adjustedDistance = distance / faceNormalLength;

  for (int i = 0; i < 3; ++i) {
    point[i] += adjustedDistance * faceNormal[i];
  }
}

std::vector<CoordinateT> readPickpoints(const std::string& fileName) {
  using seissol::initializer::convertStringToMask;
  using seissol::initializer::FileProcessor;

  auto content = FileProcessor::getFileAsStrings(fileName, "pickpoint/on-fault receiver file");
  FileProcessor::removeEmptyLines(content);

  std::vector<CoordinateT> points;
  points.reserve(content.size());
  for (const auto& line : content) {
    CoordinateT coords{};
    convertStringToMask(line, coords);
    points.push_back(coords);
  }
  return points;
}

double getDistanceFromPointToFace(const CoordinateT& point,
                                  const ExtTriangle& face,
                                  const CoordinateT& faceNormal) {

  CoordinateT diff{0.0, 0.0, 0.0};
  MeshTools::sub(face.point(0), point, diff);

  // Note: faceNormal may not be precisely a unit vector
  const double faceNormalLength = MeshTools::norm(faceNormal);
  return MeshTools::dot(faceNormal, diff) / faceNormalLength;
}

// (NOTE: only the sign really has a meaning; except maybe for some small tolerance)
// (reason: lack of normalization, probably)
double
    isInsideFace(const CoordinateT& point, const ExtTriangle& face, const CoordinateT& faceNormal) {

  // view the triangle as an intersection of hyperplanes

  double sidemin = std::numeric_limits<double>::max();
  // (the sides from point i1 to point i2; an index loop, since it runs for every fault face for
  // every on-fault receiver)
  for (std::size_t i1 = 0; i1 < ExtTriangle::size(); ++i1) {
    const auto i2 = (i1 + 1) % ExtTriangle::size();
    const auto& p1 = face.point(i1);
    const auto& p2 = face.point(i2);
    CoordinateT sidevec{0.0, 0.0, 0.0};
    CoordinateT hypersupport{0.0, 0.0, 0.0};
    MeshTools::sub(p2, p1, sidevec);
    MeshTools::cross(faceNormal, sidevec, hypersupport);
    const auto sidevalue = MeshTools::dot(hypersupport, p1);
    const auto pointvalue = MeshTools::dot(hypersupport, point);
    const auto containvalue = pointvalue - sidevalue;
    sidemin = std::min(sidemin, containvalue);
  }
  return sidemin;
}

template <typename Cfg>
PlusMinusBasisFunctions getPlusMinusBasisFunctions(const CoordinateT& pointCoords,
                                                   const geometry::CellTransform& plusTransform,
                                                   const geometry::CellTransform& minusTransform) {

  Eigen::Vector3d point(pointCoords[0], pointCoords[1], pointCoords[2]);

  const auto getBasisFunctions = [&point](const geometry::CellTransform& transform) {
    const auto referenceCoords = transform.spaceToRef(point);
    const basis_function::SampledBasisFunctions<double> sampler(
        Cfg::ConvergenceOrder, referenceCoords[0], referenceCoords[1], referenceCoords[2]);
    return sampler.data();
  };

  PlusMinusBasisFunctions basisFunctions{};
  basisFunctions.plusSide = getBasisFunctions(plusTransform);
  basisFunctions.minusSide = getBasisFunctions(minusTransform);

  return basisFunctions;
}

template <typename Cfg>
std::vector<double> getFaceBasisFunctions(const CoordinateT& pointCoords,
                                          const geometry::CellTransform& transform,
                                          std::size_t side) {
  const Eigen::Vector3d point(pointCoords[0], pointCoords[1], pointCoords[2]);
  return getFaceBasisFunctions<Cfg>(transform.spaceToRef(point), side);
}

template <typename Cfg>
PlusMinusBasisFunctions
    getPlusMinusBasisFunctions(const geometry::CellTransform::VectorEigenT& plusReference,
                               const geometry::CellTransform::VectorEigenT& minusReference) {
  const auto getBasisFunctions = [](const geometry::CellTransform::VectorEigenT& referenceCoords) {
    const basis_function::SampledBasisFunctions<double> sampler(
        Cfg::ConvergenceOrder, referenceCoords[0], referenceCoords[1], referenceCoords[2]);
    return sampler.data();
  };

  PlusMinusBasisFunctions basisFunctions{};
  basisFunctions.plusSide = getBasisFunctions(plusReference);
  basisFunctions.minusSide = getBasisFunctions(minusReference);
  return basisFunctions;
}

template <typename Cfg>
std::vector<double> getFaceBasisFunctions(const geometry::CellTransform::VectorEigenT& reference,
                                          std::size_t side) {
  // the cell's own enumeration of the face (FaceOrientation::Local)
  const geometry::ReferenceFaceMap face(side);
  const auto onFace = face.cellToFace(reference);
  std::vector<double> values(tensor::faceTrace<Cfg>::Shape[multisim::BasisDim<Cfg>]);
  basis_function::face::evaluatePolynomials(
      values.data(), onFace(0), onFace(1), static_cast<std::int32_t>(Cfg::ConvergenceOrder) - 1);
  return values;
}

geometry::FaceTransform::FaceVectorT
    closestPointOnFace(const geometry::FaceTransform& face,
                       const geometry::FaceTransform::VectorT& point,
                       const geometry::FaceTransform::FaceVectorT& start) {
  // converges quadratically where the point is on the face, and linearly, at a rate of its
  // distance over the radius of curvature, where it is off it
  constexpr int MaxIterations = 50;
  constexpr double Tolerance = 1e-14;
  geometry::FaceTransform::FaceVectorT chi = start;
  for (int iteration = 0; iteration < MaxIterations; ++iteration) {
    const auto jacobian = face.refToSpaceJacobian(chi);
    const geometry::FaceTransform::VectorT residual = point - face.refToSpace(chi);
    const geometry::FaceTransform::FaceVectorT step =
        (jacobian.transpose() * jacobian).ldlt().solve(jacobian.transpose() * residual);
    chi += step;
    if (step.norm() < Tolerance) {
      break;
    }
  }
  return chi;
}

QuadraturePointFrame quadraturePointFrame(const FaultDirections& there,
                                          const FaultDirections& own) {
  // the tangents of a frame in the normal, the strike and the dip, which stand in for the axes of
  // the medium to what turns with the fault
  const auto alongFault = [](const FaultDirections& directions) {
    const auto components = [&](const CoordinateT& vector) {
      return CoordinateT{MeshTools::dot(vector, directions.faceNormal),
                         MeshTools::dot(vector, directions.strike),
                         MeshTools::dot(vector, directions.dip)};
    };
    return FaultDirections{.faceNormal = components(directions.faceNormal),
                           .tangent1 = components(directions.tangent1),
                           .tangent2 = components(directions.tangent2)};
  };
  return QuadraturePointFrame{.stressToPoint = stressBetweenFrames(there, own),
                              .tractionToPoint =
                                  stressBetweenFrames(alongFault(there), alongFault(own)),
                              .directions = there};
}

double computeTriangleArea(ExtTriangle& triangle) {
  const auto p0 = Eigen::Vector3d(triangle.point(0).data());
  const auto p1 = Eigen::Vector3d(triangle.point(1).data());
  const auto p2 = Eigen::Vector3d(triangle.point(2).data());

  const auto vector1 = p1 - p0;
  const auto vector2 = p2 - p0;
  const auto normal = vector1.cross(vector2);
  return 0.5 * normal.norm();
}

std::size_t
    firstReceiverOfCell(std::size_t cell, std::size_t pointsPerCell, std::size_t simulationCount) {
  return cell * pointsPerCell * simulationCount;
}

int faultTagOfCell(const Receivers& receivers,
                   const std::vector<std::size_t>& order,
                   std::size_t cell,
                   std::size_t pointsPerCell,
                   std::size_t simulationCount) {
  return receivers[order[firstReceiverOfCell(cell, pointsPerCell, simulationCount)]].faultTag;
}

std::size_t globalFaceIdOfCell(const Receivers& receivers,
                               const std::vector<std::size_t>& order,
                               std::size_t cell,
                               std::size_t pointsPerCell,
                               std::size_t simulationCount) {
  return receivers[order[firstReceiverOfCell(cell, pointsPerCell, simulationCount)]]
      .globalFaultFaceId();
}
#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template TriangleQuadratureData<Cfg> generateTriangleQuadrature<Cfg>();                          \
  template void assignNearestGaussianPoint<Cfg>(Receiver & geoPoint,                               \
                                                const geometry::CellTransform& transform);         \
  template PlusMinusBasisFunctions getPlusMinusBasisFunctions<Cfg>(                                \
      const CoordinateT& pointCoords,                                                              \
      const geometry::CellTransform& plusTransform,                                                \
      const geometry::CellTransform& minusTransform);                                              \
  template std::vector<double> getFaceBasisFunctions<Cfg>(                                         \
      const CoordinateT& pointCoords, const geometry::CellTransform& transform, std::size_t side); \
  template PlusMinusBasisFunctions getPlusMinusBasisFunctions<Cfg>(                                \
      const geometry::CellTransform::VectorEigenT& plusReference,                                  \
      const geometry::CellTransform::VectorEigenT& minusReference);                                \
  template std::vector<double> getFaceBasisFunctions<Cfg>(                                         \
      const geometry::CellTransform::VectorEigenT& reference, std::size_t side);
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::dr
