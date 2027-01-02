// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_OUTPUTAUX_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_OUTPUTAUX_H_

#include "Config.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/MeshReader.h"
#include "DataTypes.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryFields.h"
#include "GeneratedCode/tensor.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace seissol {
template <int N, typename T>
auto unsafeReshape(T* ptr) -> T (*)[N] {
  return reinterpret_cast<T(*)[N]>(ptr);
}
} // namespace seissol

namespace seissol::dr {
/// Values of the friction law in double precision, which the output computes in.
template <typename T, std::size_t N>
std::array<double, N> toDouble(const std::array<T, N>& values) {
  std::array<double, N> converted{};
  std::copy(values.begin(), values.end(), converted.begin());
  return converted;
}

int getElementVertexId(int localSideId, int localFaceVertexId);

/// the triangle spanned by a face transform, in whichever space the transform maps to
ExtTriangle toExtTriangle(const geometry::FaceTransform& face);

/// the triangle a side occupies on the reference cell
ExtTriangle getReferenceTriangle(std::size_t sideIdx);

CoordinateT getMidPointTriangle(const ExtTriangle& triangle);

CoordinateT getTrianglePointByCoords(const ExtTriangle& triangle,
                                     const std::array<double, 2>& point);

CoordinateT getMidPoint(const CoordinateT& p1, const CoordinateT& p2);

/// The quadrature of a fault face of the configuration `Cfg`, in double precision whatever the
/// precision of the configuration.
template <typename Cfg>
struct TriangleQuadratureData {
  static constexpr size_t Size{tensor::quadweights<Cfg>::Shape[0]};
  std::array<double, 2 * Size> points{};
  std::array<double, Size> weights{};
};

template <typename Cfg>
TriangleQuadratureData<Cfg> generateTriangleQuadrature();

/// Assigns to the receiver the quadrature point of its face, of the configuration `Cfg`, that is
/// nearest to it in space, where `transform` maps the reference cell of the receiver to its cell.
template <typename Cfg>
void assignNearestGaussianPoint(Receiver& geoPoint, const geometry::CellTransform& transform);

/// The point of the Stroud rule on a face, for polynomials of the degree `nPoly`, that is the
/// closest to its point `nearestGpIndex` and not at the rim of the rule. Both count from zero.
int getClosestInternalStroudGp(int nearestGpIndex, int nPoly);

std::pair<int, double> getNearestFacePoint(const double targetPoint[2],
                                           const double (*facePoints)[2],
                                           std::size_t numFacePoints);

/**
 * @brief The points of the on-fault receiver file @p fileName : the three coordinates on each line
 * that is not empty.
 */
std::vector<CoordinateT> readPickpoints(const std::string& fileName);

/**
 * @brief Whether the projection of @p point along @p faceNormal onto the plane of @p face lies in
 * the face: positive inside, negative outside.
 *
 * The value is the smallest one over the sides of the face; it scales with the length of the side
 * and of the normal, so that only its sign tells much. It does not depend on the orientation of the
 * points of the face, as long as the normal is the one they give, (p1 - p0) x (p2 - p0) scaled.
 */
double
    isInsideFace(const CoordinateT& point, const ExtTriangle& face, const CoordinateT& faceNormal);

void projectPointToFace(CoordinateT& point, const ExtTriangle& face, const CoordinateT& faceNormal);

/// The distance of `point` from the plane of `face`: positive if `faceNormal`, which may have any
/// length, points from the point to the plane, and negative otherwise.
double getDistanceFromPointToFace(const CoordinateT& point,
                                  const ExtTriangle& face,
                                  const CoordinateT& faceNormal);

/// The basis functions of the configuration `Cfg` at a point on a fault face, from both sides.
template <typename Cfg>
PlusMinusBasisFunctions getPlusMinusBasisFunctions(const CoordinateT& pointCoords,
                                                   const geometry::CellTransform& plusTransform,
                                                   const geometry::CellTransform& minusTransform);

/// The further stress fields that the cells next to a face of a fault have there (see
/// LTSWeakSymmetry).
struct FieldsAtFace {
  /// the matrices for their tractions (see dr::tractionOfFields()); none for a cell without fields
  std::optional<Eigen::Matrix3d> plus;
  std::optional<Eigen::Matrix3d> minus;
  std::size_t plusSide{};
  std::size_t minusSide{};
  /// what the values that they add to lack of them
  FieldPart part{FieldPart::Whole};
};

/// Adds the tractions of the fields `fields` to the functions `functions` of a point, which is at
/// `onFace` on the reference face of the plus side.
template <typename Cfg>
void addTractionsOfFields(const FieldsAtFace& fields,
                          const Eigen::Vector2d& onFace,
                          PlusMinusBasisFunctions& functions);

/// What the strength leaves out of the normal stress (see StrengthCorrection) at the point `onFace`
/// of the reference face of the plus side, for the amplitude one of each stress field of the cell
/// on the plus side, and then of each of that on the minus side: the values there of the
/// polynomials of which the friction law takes the values `atPoints` at the quadrature points.
template <typename Cfg>
std::vector<double>
    strengthCorrectionAt(const DynamicRupture::StrengthCorrectionArray<Cfg>& atPoints,
                         const Eigen::Vector2d& onFace);

/**
 * @brief The values that the fit of the normal stress has at the corners of a face, as functions of
 * the degrees of freedom of the two cells: one entry per corner of the face @p side of the plus
 * cell.
 *
 * The strength takes the normal stress from this fit (see friction_law::StrengthFit), with
 * @p weightExponent for the weight of the points. There are no entries if it takes the one at the
 * point, with @p choice or in the configuration `Cfg`. The fit includes the tractions of the
 * further stress fields @p fields of the cells.
 */
template <typename Cfg>
std::vector<PlusMinusBasisFunctions>
    getStrengthFitFunctions(misc::StrengthNormalStress choice,
                            std::uint32_t weightExponent,
                            std::size_t side,
                            const geometry::CellTransform& plusTransform,
                            const geometry::CellTransform& minusTransform,
                            const FieldsAtFace& fields = {});

double computeTriangleArea(ExtTriangle& triangle);

/**
 * @brief The index of the first receiver an output cell owns, in the order of the output.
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
 * carry the same tag, and a mesh that tags nothing leaves it at its default. The receivers are
 * found through @p order, which gives them in the order of the output.
 */
int faultTagOfCell(const Receivers& receivers,
                   const std::vector<std::size_t>& order,
                   std::size_t cell,
                   std::size_t pointsPerCell,
                   std::size_t simulationCount);

/**
 * @brief The global identifier of the face an output cell sits on.
 *
 * Unique across the mesh, since it is built from the global element index and the side. The
 * receivers are found through @p order, which gives them in the order of the output.
 */
std::size_t globalFaceIdOfCell(const Receivers& receivers,
                               const std::vector<std::size_t>& order,
                               std::size_t cell,
                               std::size_t pointsPerCell,
                               std::size_t simulationCount);
} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_OUTPUTAUX_H_
