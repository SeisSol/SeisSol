// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_DATATYPES_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_DATATYPES_H_

#include "Core/Common/Iterator.h"
#include "Core/Memory/DataCollector.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Features/DynamicRupture/Setup/ReadParameters.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "GeneratedCode/tensor.h"
#include "Geometry.h"
#include "Kernels/Precision.h"

#include <Eigen/Dense>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstring>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace seissol::dr::output {
template <std::size_t Dim>
struct VarT {
  VarT() = default;
  [[nodiscard]] constexpr std::size_t dim() const { return Dim; }

  real* operator[](std::size_t dim) {
    assert(dim < Dim && "access is out of the Dim. bounds");
    return data[dim].data();
  }

  real& operator()(std::size_t dim, size_t level, size_t index) {
    assert(dim < Dim && "access is out of Dim. bounds");
    assert(level < maxCacheLevel && "access is out of cache bounds");
    assert(index < size && "access is out of size bounds");
    assert(!data[dim].empty() && "data has not been initialized yet");
    return data[dim][index + level * size];
  }

  real& operator()(size_t level, size_t index) {
    static_assert(Dim == 1, "access of the overload is allowed only for 1 dim variables");
    return this->operator()(0, level, index);
  }

  const real* operator[](std::size_t dim) const {
    assert(dim < Dim && "access is out of the Dim. bounds");
    return data[dim].data();
  }

  const real& operator()(std::size_t dim, size_t level, size_t index) const {
    assert(dim < Dim && "access is out of Dim. bounds");
    assert(level < maxCacheLevel && "access is out of cache bounds");
    assert(index < size && "access is out of size bounds");
    assert(!data[dim].empty() && "data has not been initialized yet");
    return data[dim][index + level * size];
  }

  const real& operator()(size_t level, size_t index) const {
    static_assert(Dim == 1, "access of the overload is allowed only for 1 dim variables");
    return this->operator()(0, level, index);
  }

  // allocates data for a var (for all dimensions and cache levels)
  // initialized to zeros if var is active.
  // Otherwise, inits with nullptr
  void allocateData(size_t dataSize) {
    size = dataSize;
    if (isActive) {
      for (std::size_t dim = 0; dim < Dim; ++dim) {
        data[dim].resize(size * maxCacheLevel);
      }
    } else {
      for (std::size_t dim = 0; dim < Dim; ++dim) {
        data[dim].resize(0);
      }
    }
  }

  void resizeCache(size_t newMaxCacheLevel) {
    maxCacheLevel = newMaxCacheLevel;
    if (isActive) {
      for (std::size_t dim = 0; dim < Dim; ++dim) {
        data[dim].resize(size * maxCacheLevel);
      }
    }
  }

  std::array<std::vector<real>, Dim> data;
  bool isActive{false};
  size_t size{0};
  size_t maxCacheLevel{1};
};

using Var1D = VarT<1>;
using Var2D = VarT<2>;
using Var3D = VarT<3>;

// Description is given in `enum VariableID`
using DrVarsT =
    std::tuple<Var2D, Var3D, Var1D, Var2D, Var3D, Var2D, Var1D, Var1D, Var1D, Var1D, Var1D, Var2D>;

enum DirectionID { Strike = 0, Dip = 1, Normal = 2 };
enum TPID { Pressure = 0, Temperature = 1 };
enum ParamID { FrictionCoefficient = 0, State = 1 };

enum VariableID {
  SlipRate = 0,
  TransientTractions,
  NormalVelocity,
  FrictionAndState,
  TotalTractions,
  Slip,
  RuptureVelocity,
  AccumulatedSlip,
  PeakSlipRate,
  RuptureTime,
  DynamicStressTime,
  ThermalPressurizationVariables,
  Size
};

const inline std::vector<std::vector<std::string>> VariableLabels = {{"SRs", "SRd"},
                                                                     {"T_s", "T_d", "P_n"},
                                                                     {"u_n"},
                                                                     {"Mud", "StV"},
                                                                     {"Ts0", "Td0", "Pn0"},
                                                                     {"Sls", "Sld"},
                                                                     {"Vr"},
                                                                     {"ASl"},
                                                                     {"PSR"},
                                                                     {"RT"},
                                                                     {"DS"},
                                                                     {"P_f", "Tmp"}};

} // namespace seissol::dr::output

namespace seissol::dr {
struct PlusMinusBasisFunctions {
  std::vector<real> plusSide;
  std::vector<real> minusSide;
};

/**
  The frame of the fault which the output is given in: its directions, the rotations into them, and
  the map from the coordinates of the reference face to the tangential ones of the frame.
 */
struct OutputFrame {
  FaultDirections faultDirections{};
  std::array<real, seissol::tensor::stressRotationMatrix::size()> stressGlbToDipStrikeAligned{};
  std::array<real, seissol::tensor::stressRotationMatrix::size()> stressFaceAlignedToGlb{};
  std::array<real, seissol::tensor::Tinv::size()> glbToFaceAlignedData{};
  Eigen::Matrix<real, 2, 2> jacobianT2d{Eigen::Matrix<real, 2, 2>::Zero()};
};

/**
  Data of a single fault face taking part in the output.

  Everything stored here is a function of the fault face alone, so it is set up once per face and
  evaluated once per face and time step, no matter how many output points the face carries.
 */
struct OutputFace {
  std::size_t faultFaceIndex{};
  ::seissol::initializer::StoragePosition position;

  std::size_t elementIndex{};
  std::size_t localFaceSideId{};

  /// the frame of the face, which the output at all of its points is given in where it is plane
  OutputFrame frame;

  // gather indices into ReceiverOutputData::deviceDataCollector
  std::size_t deviceDataPlus{};
  std::size_t deviceDataMinus{};
};

/**
  What a point on a curved face reads off the quadrature point it reads the fault at -- the stress
  the fault starts out under, and the slip -- is given in the frame of the fault there. This turns
  it into the frame of the point.
 */
struct QuadraturePointFrame {
  /// turns the six components of a stress in the frame of the quadrature point into the ones in
  /// the frame of the point; column-major
  std::array<real, 36> stressToPoint{};
  /// the tangents of the frame of the quadrature point, which the slip is given along
  std::array<double, 3> tangent1{};
  std::array<double, 3> tangent2{};

  /// a stress in the frame of the quadrature point, in the one of the point
  [[nodiscard]] std::array<real, 6> turn(const std::array<real, 6>& stress) const {
    std::array<real, 6> turned{};
    for (std::size_t column = 0; column < 6; ++column) {
      for (std::size_t row = 0; row < 6; ++row) {
        turned[row] += stressToPoint[row + 6 * column] * stress[column];
      }
    }
    return turned;
  }
};

/**
  Data of a single output location on a fault face; i.e. everything which depends on the position
  within the face, but not on the simulation a receiver belongs to.
 */
struct OutputPoint {
  std::size_t faceId{};
  PlusMinusBasisFunctions basisFunctions;
  /// the face basis at the point, in the reference face of the plus side, which reads the traces of
  /// either side at it (see getFaceBasisFunctions)
  std::vector<real> faceBasisFunctions;
  std::size_t nearestGpIndex{};
  std::size_t nearestInternalGpIndex{};
  /// On a curved face the frame of the fault turns along the face. A point then gives what it
  /// evaluates itself -- the state there -- in the frame it has itself, which replaces the one of
  /// the face, and turns what it reads off the quadrature point nearest to it into that frame.
  std::optional<OutputFrame> frame;
  std::optional<QuadraturePointFrame> quadraturePointFrame;
};

/**
  The face -> point -> receiver hierarchy of the on-fault output, in CSR form.

  A face owns a contiguous range of points, and a point owns a contiguous range of receivers. The
  receivers are renumbered while the topology is built, which is what makes the ranges contiguous
  and reduces the structure to two offset vectors -- no index arrays are needed.

    points of face f:     [pointOffset[f],     pointOffset[f + 1])
    receivers of point p: [receiverOffset[p],  receiverOffset[p + 1])
 */
struct OutputTopology {
  std::vector<OutputFace> faces;
  std::vector<OutputPoint> points;
  std::vector<std::size_t> pointOffset{0};
  std::vector<std::size_t> receiverOffset{0};

  [[nodiscard]] std::size_t faceCount() const { return faces.size(); }
  [[nodiscard]] std::size_t pointCount() const { return points.size(); }
  [[nodiscard]] std::size_t receiverCount() const { return receiverOffset.back(); }

  [[nodiscard]] auto pointsOf(std::size_t face) const {
    return common::range(pointOffset[face], pointOffset[face + 1]);
  }

  [[nodiscard]] auto receiversOf(std::size_t point) const {
    return common::range(receiverOffset[point], receiverOffset[point + 1]);
  }

  /**
    The first receiver of a point; usable wherever a representative of the point is needed (e.g.
    for its coordinates, which all its receivers share).
   */
  [[nodiscard]] std::size_t representative(std::size_t point) const {
    return receiverOffset[point];
  }

  /// the frame the output at a point is given in: its own where it has one, else its face's
  [[nodiscard]] const OutputFrame& frameOf(std::size_t point) const {
    const auto& frame = points[point].frame;
    return frame.has_value() ? frame.value() : faces[points[point].faceId].frame;
  }

  void addFace(const OutputFace& face) {
    faces.push_back(face);
    pointOffset.push_back(points.size());
  }

  void addPoint(const OutputPoint& point, std::size_t receiverCount) {
    points.push_back(point);
    receiverOffset.push_back(receiverOffset.back() + receiverCount);
    pointOffset.back() = points.size();
  }
};

struct ReceiverOutputData {
  output::DrVarsT vars;
  std::vector<Receiver> receivers;
  OutputTopology topology;

  std::vector<double> cachedTime;
  size_t currentCacheLevel{0};
  size_t maxCacheLevel{50};
  bool isActive{false};
  std::optional<int64_t> clusterId;

  std::unique_ptr<parallel::DataCollector<real>> deviceDataCollector;
  std::size_t cellCount{0};

  std::unordered_map<std::size_t, std::unique_ptr<parallel::DataCollectorUntyped>> deviceVariables;
  std::optional<parallel::runtime::StreamRuntime> extraRuntime;
};
} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_DATATYPES_H_
