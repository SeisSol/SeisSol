// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_DATATYPES_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_DATATYPES_H_

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Iterator.h"
#include "Core/Memory/DataCollector.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Parallel/Runtime/HostActor.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "GeneratedCode/general/tensor.h"
#include "GeneratedCode/tensor.h"
#include "Geometry.h"

#include <Eigen/Dense>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace seissol::dr::output {
/// The values one output variable records, per component, cache level and receiver; in double, as
/// the fault output writes them.
template <std::size_t Dim>
struct VarT {
  VarT() = default;
  [[nodiscard]] constexpr std::size_t dim() const { return Dim; }

  double* operator[](std::size_t dim) {
    assert(dim < Dim && "access is out of the Dim. bounds");
    return data[dim].data();
  }

  double& operator()(std::size_t dim, size_t level, size_t index) {
    assert(dim < Dim && "access is out of Dim. bounds");
    assert(level < maxCacheLevel && "access is out of cache bounds");
    assert(index < size && "access is out of size bounds");
    assert(!data[dim].empty() && "data has not been initialized yet");
    return data[dim][index + level * size];
  }

  double& operator()(size_t level, size_t index) {
    static_assert(Dim == 1, "access of the overload is allowed only for 1 dim variables");
    return this->operator()(0, level, index);
  }

  const double* operator[](std::size_t dim) const {
    assert(dim < Dim && "access is out of the Dim. bounds");
    return data[dim].data();
  }

  const double& operator()(std::size_t dim, size_t level, size_t index) const {
    assert(dim < Dim && "access is out of Dim. bounds");
    assert(level < maxCacheLevel && "access is out of cache bounds");
    assert(index < size && "access is out of size bounds");
    assert(!data[dim].empty() && "data has not been initialized yet");
    return data[dim][index + level * size];
  }

  const double& operator()(size_t level, size_t index) const {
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

  std::array<std::vector<double>, Dim> data;
  bool isActive{false};
  size_t size{0};
  size_t maxCacheLevel{1};
};

using Var1D = VarT<1>;
using Var2D = VarT<2>;
using Var3D = VarT<3>;

/// The variables of the fault output, in the order of the constants of VariableID.
using DrVarsT =
    std::tuple<Var2D, Var3D, Var1D, Var2D, Var3D, Var2D, Var1D, Var1D, Var1D, Var1D, Var1D, Var2D>;

/// The components of the vector variables of the fault output.
struct DirectionID {
  static constexpr std::size_t Strike = 0;
  static constexpr std::size_t Dip = 1;
  static constexpr std::size_t Normal = 2;
};

/// The components of the thermal pressurization variable of the fault output.
struct TPID {
  static constexpr std::size_t Pressure = 0;
  static constexpr std::size_t Temperature = 1;
};

/// The components of the friction and state variable of the fault output.
struct ParamID {
  static constexpr std::size_t FrictionCoefficient = 0;
  static constexpr std::size_t State = 1;
};

/// The variables of the fault output, as indices into DrVarsT and VariableLabels.
struct VariableID {
  static constexpr std::size_t SlipRate = 0;
  static constexpr std::size_t TransientTractions = 1;
  static constexpr std::size_t NormalVelocity = 2;
  static constexpr std::size_t FrictionAndState = 3;
  static constexpr std::size_t TotalTractions = 4;
  static constexpr std::size_t Slip = 5;
  static constexpr std::size_t RuptureVelocity = 6;
  static constexpr std::size_t AccumulatedSlip = 7;
  static constexpr std::size_t PeakSlipRate = 8;
  static constexpr std::size_t RuptureTime = 9;
  static constexpr std::size_t DynamicStressTime = 10;
  static constexpr std::size_t ThermalPressurizationVariables = 11;
  static constexpr std::size_t Size = 12;
};

static_assert(std::tuple_size_v<DrVarsT> == VariableID::Size,
              "DrVarsT holds one entry per variable of VariableID.");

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
// The output computes in double precision, whatever the precision of the configuration of a face:
// the slip rate is the difference of two tractions, which are large against it.

/// The basis functions at an output point on both sides of the fault, in the order of the
/// configuration of its face; and the face basis at the point in the parametrisation of either
/// side, which the side writes its traces on the fault face in (see getFaceBasisFunctions).
struct PlusMinusBasisFunctions {
  std::vector<double> plusSide;
  std::vector<double> minusSide;
  std::vector<double> faceBasisPlus;
  std::vector<double> faceBasisMinus;
};

/// The transformations of a fault face of the configuration `Cfg` that the output applies.
template <typename Cfg>
struct FaceTransform {
  std::array<double, seissol::general::tensor::stressRotationMatrix::size()>
      stressGlbToDipStrikeAligned{};
  std::array<double, seissol::general::tensor::stressRotationMatrix::size()>
      stressFaceAlignedToGlb{};
  std::array<double, seissol::tensor::rotateToFace<Cfg>::size()> glbToFaceAlignedData{};
  Eigen::Matrix2d jacobianT2d{Eigen::Matrix2d::Zero()};
};

/**
  The frame of the fault which the output is given in: its directions, the rotations into them, and
  the map from the coordinates of the reference face to the tangential ones of the frame.
 */
struct OutputFrame {
  FaultDirections faultDirections{};
  /// in the configuration of the face
  ConfigVariantOf<FaceTransform> transform;
};

/**
  What a point on a curved face reads off the quadrature point it reads the fault at -- the stress
  the fault starts out under, and the slip -- is given in the frame of the fault there. This turns
  it into the frame of the point (see quadraturePointFrame()).

  A stress of the medium is the same at both of them, but acts on a plane of another direction at
  either. The slip turns with the fault instead, i.e. it has the same components along the strike
  and the dip at both of them, and so does a traction that the fault files give along the normal,
  the strike and the dip.
 */
struct QuadraturePointFrame {
  /// turns the six components of a stress of the medium in the frame of the quadrature point into
  /// the ones in the frame of the point; column-major
  std::array<double, 36> stressToPoint{};
  /// the same for a traction that the fault files give
  std::array<double, 36> tractionToPoint{};
  /// the directions of the fault at the quadrature point; its slip is given along the tangents
  FaultDirections directions{};

  /// a stress of the medium in the frame of the quadrature point, in the one of the point
  [[nodiscard]] std::array<double, 6> turnStress(const std::array<double, 6>& stress) const {
    return turn(stressToPoint, stress);
  }

  /// a traction that the fault files give in the frame of the quadrature point, in the one of the
  /// point
  [[nodiscard]] std::array<double, 6> turnTraction(const std::array<double, 6>& stress) const {
    return turn(tractionToPoint, stress);
  }

  private:
  static std::array<double, 6> turn(const std::array<double, 36>& toPoint,
                                    const std::array<double, 6>& stress) {
    std::array<double, 6> turned{};
    for (std::size_t column = 0; column < stress.size(); ++column) {
      for (std::size_t row = 0; row < stress.size(); ++row) {
        turned[row] += toPoint[row + 6 * column] * stress[column];
      }
    }
    return turned;
  }
};

/**
  Data of a single fault face taking part in the output.

  Everything stored here is a function of the fault face alone, so it is set up once per face and
  evaluated once per face and time step, no matter how many output points the face carries.
 */
struct OutputFace {
  std::size_t faultFaceIndex{};
  // the simulation copy of the face
  std::size_t copy{};
  ::seissol::initializer::StoragePosition position;

  std::size_t elementIndex{};
  std::size_t localFaceSideId{};

  /// the frame of the face, which the output at all of its points is given in where it is plane
  OutputFrame frame;

  /// a block in ReceiverOutputData::deviceDataCollector
  struct GatheredBlock {
    std::size_t set{};
    std::size_t index{};
  };
  /// what the cells of the plus and of the minus side wrote on the face
  std::array<GatheredBlock, 2> deviceData{};
};

/**
  Data of a single output location on a fault face; i.e. everything which depends on the position
  within the face, but not on the simulation a receiver belongs to.
 */
struct OutputPoint {
  std::size_t faceId{};
  PlusMinusBasisFunctions basisFunctions;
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

/// The receivers of an output on the fault and what it records of them: for the elementwise output,
/// all receivers of the rank; for an output of receivers, those on one layer of faces, with the
/// samples since the last write. A ReceiverBasedOutputBuilder sets it up, and ReceiverOutput fills
/// it.
struct ReceiverOutputData {
  output::DrVarsT vars;
  std::vector<Receiver> receivers;
  OutputTopology topology;
  /// the receivers in the order the builder generated them, by their index in `receivers`; the
  /// elementwise output writes them in this order (cell-major, then point and simulation)
  std::vector<std::size_t> outputOrder;

  std::vector<double> cachedTime;
  size_t currentCacheLevel{0};
  size_t maxCacheLevel{50};

  /// the traces of the time derivatives that the cells next to the faces write on them: a set per
  /// configuration of the cells, by its id
  std::unique_ptr<parallel::DataCollectorUntyped> deviceDataCollector;

  /// the variables of the faces, all gathered by one kernel; null without any
  std::unique_ptr<parallel::DataCollectorUntyped> deviceVariables;
  /// the set of each variable (by its index in the storage) in deviceVariables
  std::unordered_map<std::size_t, std::size_t> deviceVariableSets;
  std::optional<parallel::runtime::StreamRuntime> extraRuntime;

  /// with the host actor (instead of the extra runtime): the samples, taken once the device has
  /// gathered the data of a step into a buffer of its own: the start of the step (at run time), the
  /// derivatives at dataOffset, the variables at variablesOffset
  std::unique_ptr<parallel::runtime::HostActor::Queue> hostQueue;
  std::size_t dataOffset{0};
  std::size_t variablesOffset{0};
  /// the buffer that the work of the host actor reads at the moment; null for the collectors
  const void* gathered{nullptr};

  /// the block `block` of the gathered derivatives
  [[nodiscard]] const void* gatheredData(const OutputFace::GatheredBlock& block) const {
    if (gathered != nullptr) {
      return deviceDataCollector->get(
          block.set, block.index, static_cast<const std::uint8_t*>(gathered) + dataOffset);
    }
    return deviceDataCollector->get(block.set, block.index);
  }

  /// the gathered variable of set `set` of face `face`
  [[nodiscard]] const void* gatheredVariable(std::size_t set, std::size_t face) const {
    if (gathered != nullptr) {
      return deviceVariables->get(
          set, face, static_cast<const std::uint8_t*>(gathered) + variablesOffset);
    }
    return deviceVariables->get(set, face);
  }

  /// a variable of the friction state of all faces, one face after the other
  struct FaceData {
    std::vector<std::uint8_t> data;
    std::size_t faceBytes{0};
  };

  /// The friction state of the faces at the start of the current time step, by variable (its index
  /// in the storage); the samples within the step interpolate between it and the state at the end.
  /// Empty before the first time step.
  std::unordered_map<std::size_t, FaceData> stepStart;
};
} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_DATATYPES_H_
