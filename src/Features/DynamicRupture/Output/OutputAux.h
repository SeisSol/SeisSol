// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_OUTPUTAUX_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_OUTPUTAUX_H_

#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/MeshReader.h"
#include "DataTypes.h"

#include <array>
#include <cstddef>
#include <memory>
#include <vector>

namespace seissol {
template <int N, typename T>
auto unsafe_reshape(T* ptr) -> T (*)[N] {
  return reinterpret_cast<T(*)[N]>(ptr);
}
} // namespace seissol

namespace seissol::dr {
int getElementVertexId(int localSideId, int localFaceVertexId);

/// the triangle spanned by a face transform, in whichever space the transform maps to
ExtTriangle toExtTriangle(const geometry::FaceTransform& face);

/// the triangle a side occupies on the reference cell
ExtTriangle getReferenceTriangle(std::size_t sideIdx);

CoordinateT getMidPointTriangle(const ExtTriangle& triangle);

CoordinateT getTrianglePointByCoords(const ExtTriangle& triangle,
                                     const std::array<double, 2>& point);

CoordinateT getMidPoint(const CoordinateT& p1, const CoordinateT& p2);

struct TriangleQuadratureData {
  static constexpr size_t Size{tensor::quadweights::Shape[0]};
  std::array<double, 2 * Size> points{};
  std::array<double, Size> weights{};
};

TriangleQuadratureData generateTriangleQuadrature();

void assignNearestGaussianPoints(Receivers& geoPoints);

int getClosestInternalStroudGp(int nearestGpIndex, int nPoly);

std::pair<int, double> getNearestFacePoint(const double targetPoint[2],
                                           const double (*facePoints)[2],
                                           std::size_t numFacePoints);

double
    isInsideFace(const CoordinateT& point, const ExtTriangle& face, const CoordinateT& faceNormal);

void projectPointToFace(CoordinateT& point, const ExtTriangle& face, const CoordinateT& faceNormal);

double getDistanceFromPointToFace(const CoordinateT& point,
                                  const ExtTriangle& face,
                                  const CoordinateT& faceNormal);

PlusMinusBasisFunctions getPlusMinusBasisFunctions(const CoordinateT& pointCoords,
                                                   const geometry::CellTransform& plusTransform,
                                                   const geometry::CellTransform& minusTransform);

/// the basis functions of the two sides at a point, given in the reference cell of either side
PlusMinusBasisFunctions
    getPlusMinusBasisFunctions(const geometry::CellTransform::VectorEigenT& plusReference,
                               const geometry::CellTransform::VectorEigenT& minusReference);

/// the face basis functions at a point of a fault face, given in the reference face of the plus
/// side: what reads the traces both sides write on the face there (LTS::FaceBuffers)
std::vector<real> getFaceBasisFunctions(const geometry::ReferenceFaceMap::FaceVectorT& onFace);

/**
 * The point of a face closest to a point in space, as a face coordinate: Gauss-Newton on the
 * distance between the two, from the face coordinate `start`. On a plane face it is the orthogonal
 * projection; on a curved face it is the foot of the perpendicular nearest to `start`.
 */
geometry::FaceTransform::FaceVectorT
    closestPointOnFace(const geometry::FaceTransform& face,
                       const geometry::FaceTransform::VectorT& point,
                       const geometry::FaceTransform::FaceVectorT& start);

real computeTriangleArea(ExtTriangle& triangle);

/**
 * @brief The index of the first receiver an output cell owns.
 *
 * The refiner emits the receivers of a cell point-major and simulation-minor, so a cell owns
 * @p pointsPerCell * @p simulationCount consecutive entries. Properties that every receiver of
 * the cell shares are read off the first of them.
 */
std::size_t
    firstReceiverOfCell(std::size_t cell, std::size_t pointsPerCell, std::size_t simulationCount);

/**
 * @brief The fault tag of an output cell, as the mesh assigned it to the face.
 *
 * This is the group the face was tagged with in the mesh file, not an identifier: several faces
 * carry the same tag, and a mesh that tags nothing leaves it at its default.
 */
int faultTagOfCell(const Receivers& receivers,
                   std::size_t cell,
                   std::size_t pointsPerCell,
                   std::size_t simulationCount);

/**
 * @brief The global identifier of the face an output cell sits on.
 *
 * Unique across the mesh, since it is built from the global element index and the side.
 */
std::size_t globalFaceIdOfCell(const Receivers& receivers,
                               std::size_t cell,
                               std::size_t pointsPerCell,
                               std::size_t simulationCount);
} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_OUTPUTAUX_H_
