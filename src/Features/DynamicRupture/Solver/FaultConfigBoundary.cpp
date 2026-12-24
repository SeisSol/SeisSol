// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "FaultConfigBoundary.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Monitoring/Metric.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/StarOperands.h"

#include <algorithm>
#include <any>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <tuple>
#include <utils/logger.h>
#include <vector>

namespace seissol::dr {

namespace {

/// How much there is to the Riemann problem of a medium at a fault (see faultConfig()).
int mediumRank(model::MaterialType type) {
  switch (type) {
  case model::MaterialType::Poroelastic:
    return 3;
  case model::MaterialType::Anisotropic:
    return 2;
  case model::MaterialType::Elastic:
    [[fallthrough]];
  case model::MaterialType::Viscoelastic:
    return 1;
  default:
    return 0;
  }
}

} // namespace

ConfigId faultConfig(ConfigId plus, ConfigId minus) {
  const auto precedence = [](ConfigId config) {
    const auto& value = configValue(config);
    // the last entry only makes the choice the same whichever of the two is the plus side
    return std::tuple(mediumRank(value.materialType),
                      value.convergenceOrder,
                      value.precision == RealType::F64,
                      static_cast<int>(value.variant),
                      -static_cast<std::int64_t>(config));
  };
  return precedence(plus) < precedence(minus) ? minus : plus;
}

bool faultConvertible(ConfigId first, ConfigId second) {
  return dispatchConfig(first, [&](auto firstCfg) {
    return dispatchConfig(second, [&](auto secondCfg) {
      return FaultConvertible<decltype(firstCfg), decltype(secondCfg)>;
    });
  });
}

} // namespace seissol::dr

namespace seissol::kernels {

namespace {

/// The states on a face of a fault of the configuration `Cfg` at its points, column by column.
template <typename Cfg, typename RealT>
using StateColumns = dr::misc::PointColumns<init::QInterpolated<Cfg>, RealT>;

/// How many states a face of a fault of the configuration `Cfg` has in a column, without the
/// padding: one per point and fused simulation.
template <typename Cfg>
constexpr std::size_t StateCount = dr::misc::NumBoundaryGaussPoints<Cfg> * Cfg::NumSimulations;

/// The quantities of a state of the configuration `Cfg` that the friction law imposes: the traction
/// and the velocity, and in a solid with a fluid the pressure of it and its flux through the fault.
template <typename Cfg>
constexpr auto ImposedQuantities = [] {
  using namespace dr::misc::quantity_indices;
  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Poroelastic) {
    return std::array<std::uint32_t, 8>{N, T1, T2, U, V, W, FP, FU};
  } else {
    return std::array<std::uint32_t, 6>{N, T1, T2, U, V, W};
  }
}();

/// Whether a face of a fault of the configuration `Cfg` imposes, and a side of it lifts, the
/// quantity `quantity` less that of the side's own trace (see FaultSubtractsOwnTrace).
template <typename Cfg>
constexpr bool imposedAsChange(std::uint32_t quantity) {
  return FaultSubtractsOwnTrace<Cfg> && dr::misc::isVelocity(quantity);
}

/// Whether a side in the configuration `SideCfg` can take the state that a face in the
/// configuration `Cfg` imposes on it as it is: at the same points, and in the same form.
template <typename Cfg, typename SideCfg>
constexpr bool TakesStateOfFace = Cfg::ConvergenceOrder == SideCfg::ConvergenceOrder &&
                                  FaultSubtractsOwnTrace<Cfg> == FaultSubtractsOwnTrace<SideCfg>;

// (a build whose configurations all convert into each other never asks for it)
[[maybe_unused]] void failWithoutConversion(ConfigId from, ConfigId into) {
  // checkConfigBoundaries admits only the faults between configurations that convert
  logError() << "No conversion from the configuration" << configName(configValue(from)) << "into"
             << configName(configValue(into)) << "was generated.";
}

/// Evaluates `trace`, a trace on a face of a fault in the parametrisation of the side `side`
/// (0 plus, 1 minus), at the points of the face, in the coordinates of the fault.
template <typename Cfg>
void evaluateAtPoints(const Real<Cfg>* trace,
                      std::size_t side,
                      const DRGodunovData<Cfg>& godunovData,
                      Real<Cfg>* atPoints) {
  static const auto HostPool = seissol::Pool<Cfg>::host();
  dynamicRupture::kernel::evaluateAndRotateTraceAtInterpolationPoints<Cfg> krnl;
  krnl.bindGlobals(HostPool);
  bindFaultRotation<Cfg>(krnl, godunovData.dataTinvT);
  krnl.faceTraceNeighbor = trace;
  krnl.QInterpolated = atPoints;
  krnl.execute(side);
}

/// Copies the state `state` at the points of a face of the configuration `Cfg` to `target`, that at
/// the points of the configuration `SideCfg`, which has the same ones.
template <typename Cfg, typename SideCfg>
void copyState(const Real<Cfg>* state, Real<SideCfg>* target) {
  static_assert(StateCount<Cfg> == StateCount<SideCfg>);
  // a side has no quantity that the face does not have, the memory variables aside, for which no
  // state is imposed
  constexpr std::size_t Shared =
      std::min(dr::misc::NumQuantities<Cfg>, dr::misc::NumQuantities<SideCfg>);
  const StateColumns<Cfg, const Real<Cfg>> from(state);
  const StateColumns<SideCfg, Real<SideCfg>> to(target);
  for (std::size_t quantity = 0; quantity < Shared; ++quantity) {
#pragma omp simd
    for (std::size_t i = 0; i < StateCount<Cfg>; ++i) {
      to[quantity][i] = static_cast<Real<SideCfg>>(from[quantity][i]);
    }
  }
}

/**
 * What the friction law changed of the state of a side over the step, at the points of a face of
 * the configuration `Cfg`, into `change`: the state `imposed` that it imposed on the side, less the
 * one it read of the side at its points in time, `read`, integrated with their weights `weights`.
 * It is zero in the quantities that the friction law does not impose.
 */
template <typename Cfg>
void changeOfState(const Real<Cfg>* imposed,
                   const seissol::DynamicRupture::QInterpolatedTimeArray<Cfg>& read,
                   const std::vector<double>& weights,
                   Real<Cfg>* change) {
  using real = Real<Cfg>;
  std::fill_n(change, tensor::QInterpolated<Cfg>::size(), static_cast<real>(0));
  const StateColumns<Cfg, const real> from(imposed);
  const StateColumns<Cfg, real> to(change);
  for (const auto quantity : ImposedQuantities<Cfg>) {
    std::copy_n(from[quantity], StateCount<Cfg>, to[quantity]);
    if (imposedAsChange<Cfg>(quantity)) {
      continue;
    }
    for (std::size_t point = 0; point < dr::misc::TimeSteps<Cfg>; ++point) {
      const StateColumns<Cfg, const real> atPoint(read[point]);
      const auto weight = static_cast<real>(weights[point]);
#pragma omp simd
      for (std::size_t i = 0; i < StateCount<Cfg>; ++i) {
        to[quantity][i] -= weight * atPoint[quantity][i];
      }
    }
  }
}

/// Adds the state `own` that a side has itself at the points of a face to `target`, the change of
/// it there; but for the quantities whose change alone the side lifts.
template <typename Cfg>
void addOwnState(const Real<Cfg>* own, Real<Cfg>* target) {
  const StateColumns<Cfg, const Real<Cfg>> from(own);
  const StateColumns<Cfg, Real<Cfg>> to(target);
  for (const auto quantity : ImposedQuantities<Cfg>) {
    if (imposedAsChange<Cfg>(quantity)) {
      continue;
    }
#pragma omp simd
    for (std::size_t i = 0; i < StateCount<Cfg>; ++i) {
      to[quantity][i] += from[quantity][i];
    }
  }
}

/**
 * Takes the part of the state `state` that enters the cell of the side `side` (0 plus, 1 minus)
 * through the face out of `target`, both at the points of the face, and leaves the part of it that
 * leaves the cell. The waves that travel along the normal of the fault, which points out of the
 * cell of the plus side, have the traction t = -Z v, those against it t = Z v; so of a state
 * (t, v), the part (t + Z v, v + Y t) / 2 enters the cell of the plus side, and
 * (t - Z v, v - Y t) / 2 that of the minus side.
 */
template <typename Cfg>
void subtractIncoming(const Real<Cfg>* state,
                      std::size_t side,
                      const dr::FaultAbsorption<Cfg>& absorption,
                      Real<Cfg>* target) {
  using real = Real<Cfg>;
  using namespace dr::misc::quantity_indices;
  constexpr auto Dim = dr::FaultAbsorption<Cfg>::Dim;
  constexpr std::array<std::size_t, Dim> Traction{N, T1, T2};
  constexpr std::array<std::size_t, Dim> Velocity{U, V, W};
  const StateColumns<Cfg, const real> from(state);
  const StateColumns<Cfg, real> to(target);
  const auto half = static_cast<real>(0.5);
  const auto sign = static_cast<real>(side == 0 ? 1 : -1);
#pragma omp simd
  for (std::size_t i = 0; i < StateCount<Cfg>; ++i) {
    for (std::size_t row = 0; row < Dim; ++row) {
      real traction = 0;
      real velocity = 0;
      for (std::size_t column = 0; column < Dim; ++column) {
        traction += absorption.impedance[column * Dim + row] * from[Velocity[column]][i];
        velocity += absorption.admittance[column * Dim + row] * from[Traction[column]][i];
      }
      to[Traction[row]][i] -= half * (from[Traction[row]][i] + sign * traction);
      to[Velocity[row]][i] -= half * (from[Velocity[row]][i] + sign * velocity);
    }
  }
}

} // namespace

template <typename Cfg>
void faultTraceOfDofs(ConfigId config, std::size_t cellSide, const void* dofs, Real<Cfg>* trace) {
  dispatchConfig(config, [&](auto sideCfg) {
    using SideCfg = decltype(sideCfg);
    if constexpr (FaultTraceConvertible<Cfg, SideCfg>) {
      using SideReal = Real<SideCfg>;
      // the degrees of freedom of a cell on another rank need not be aligned
      static_assert(tensor::Q<SideCfg>::size() == tensor::I<SideCfg>::size());
      alignas(Alignment) SideReal ofCell[tensor::Q<SideCfg>::size()];
      std::memcpy(ofCell, dofs, sizeof(ofCell));

      static const auto HostPool = seissol::Pool<SideCfg>::host();
      alignas(Alignment) SideReal ofSide[SolverOf<SideCfg>::FaceTraceSize];
      kernel::faceTrace<SideCfg> krnl;
      krnl.bindGlobals(HostPool);
      krnl.I = ofCell;
      krnl.faceTrace = ofSide;
      krnl.execute(cellSide);

      const auto* converted = faultTraceIn<Cfg, SideCfg>(ofSide, trace);
      if (converted != trace) {
        std::copy_n(converted, SolverOf<Cfg>::FaceTraceSize, trace);
      }
    } else {
      failWithoutConversion(config, configIdOf<Cfg>());
    }
  });
}

template <typename Cfg>
void faultTraceAtTime(
    ConfigId config, double time, double timestep, const void* faceDerivatives, Real<Cfg>* trace) {
  dispatchConfig(config, [&](auto sideCfg) {
    using SideCfg = decltype(sideCfg);
    if constexpr (FaultTraceConvertible<Cfg, SideCfg>) {
      using SideReal = Real<SideCfg>;
      alignas(Alignment) SideReal ofSide[SolverOf<SideCfg>::FaceTraceSize];
      Time<SideCfg> timeKernel;
      timeKernel.evaluateTrace(timeBasis<SideCfg>().point(time, timestep),
                               static_cast<const SideReal*>(faceDerivatives),
                               ofSide);
      const auto* converted = faultTraceIn<Cfg, SideCfg>(ofSide, trace);
      if (converted != trace) {
        std::copy_n(converted, SolverOf<Cfg>::FaceTraceSize, trace);
      }
    } else {
      failWithoutConversion(config, configIdOf<Cfg>());
    }
  });
}

template <typename Cfg>
FaultConfigBoundary<Cfg>::FaultConfigBoundary(seissol::DynamicRupture::Layer& faces,
                                              FaultSides::Storage& sides)
    : sides_(&sides), contains_(faces.size(), false),
      faceInformation_(faces.var<seissol::DynamicRupture::FaceInformation>()),
      godunovData_(faces.var<seissol::DynamicRupture::GodunovData>(Cfg())),
      otherSides_(faces.var<seissol::DynamicRupture::OtherSides>()),
      timeDerivatives_{faces.var<seissol::DynamicRupture::TimeDerivativePlus>(),
                       faces.var<seissol::DynamicRupture::TimeDerivativeMinus>()},
      qInterpolated_{faces.var<seissol::DynamicRupture::QInterpolatedPlus>(Cfg()),
                     faces.var<seissol::DynamicRupture::QInterpolatedMinus>(Cfg())},
      imposedStates_{faces.var<seissol::DynamicRupture::ImposedStatePlus>(Cfg()),
                     faces.var<seissol::DynamicRupture::ImposedStateMinus>(Cfg())} {
  for (std::size_t face = 0; face < faces.size(); ++face) {
    const auto& configs = faceInformation_[face].sideConfigs;
    if (std::ranges::any_of(configs, [](ConfigId config) { return config != configIdOf<Cfg>(); })) {
      faces_.push_back(face);
      contains_[face] = true;
      for (const auto config : configs) {
        coefficients_.try_emplace(config);
      }
    }
  }
}

template <typename Cfg>
void FaultConfigBoundary<Cfg>::setStep(const std::vector<double>& timePoints,
                                       const std::vector<double>& timeWeights,
                                       double timestep) {
  assert(timePoints.size() == dr::misc::TimeSteps<Cfg> && timeWeights.size() == timePoints.size());
  timeWeights_ = timeWeights;
  for (auto& [config, coefficients] : coefficients_) {
    dispatchConfig(config, [&](auto sideCfg) {
      coefficients = timeBasis<decltype(sideCfg)>().collocate(timePoints, timestep);
    });
  }
}

template <typename Cfg>
template <typename SideCfg>
void FaultConfigBoundary<Cfg>::interpolateSide(std::size_t face, std::size_t side) const {
  using SideReal = Real<SideCfg>;
  const auto& coefficients = std::any_cast<const std::vector<TimeCoefficients<SideCfg>>&>(
      coefficients_.at(configIdOf<SideCfg>()));
  const auto* derivatives = static_cast<const SideReal*>(timeDerivatives_[side][face]);
  assert(derivatives != nullptr);

  // the trace of the side over the step, which it takes the state that the face imposes against
  SideReal* integrated = nullptr;
  if constexpr (!TakesStateOfFace<Cfg, SideCfg>) {
    const auto& position = otherSides_[face][side];
    if (position != initializer::StoragePosition::NullPosition) {
      integrated = sides_->layer(position.color)
                       .template var<FaultSides::IntegratedTrace>(SideCfg())[position.cell];
      std::fill_n(integrated, SolverOf<SideCfg>::FaceTraceSize, static_cast<SideReal>(0));
    }
  }

  alignas(Alignment) SideReal ofSide[SolverOf<SideCfg>::FaceTraceSize];
  alignas(Alignment) real buffer[SolverOf<Cfg>::FaceTraceSize];
  Time<SideCfg> timeKernel;
  for (std::size_t point = 0; point < dr::misc::TimeSteps<Cfg>; ++point) {
    timeKernel.evaluateTrace(coefficients[point], derivatives, ofSide);
    if (integrated != nullptr) {
      const auto weight = static_cast<SideReal>(timeWeights_[point]);
#pragma omp simd
      for (std::size_t i = 0; i < SolverOf<SideCfg>::FaceTraceSize; ++i) {
        integrated[i] += weight * ofSide[i];
      }
    }
    // the conversion keeps the parametrisation of the side
    const auto* trace = faultTraceIn<Cfg, SideCfg>(ofSide, buffer);
    evaluateAtPoints<Cfg>(trace, side, godunovData_[face], qInterpolated_[side][face][point]);
  }
}

template <typename Cfg>
void FaultConfigBoundary<Cfg>::interpolate(std::size_t face) const {
  for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
    const auto config = faceInformation_[face].sideConfigs[side];
    dispatchConfig(config, [&](auto sideCfg) {
      using SideCfg = decltype(sideCfg);
      if constexpr (dr::FaultConvertible<Cfg, SideCfg>) {
        interpolateSide<SideCfg>(face, side);
      } else {
        failWithoutConversion(config, configIdOf<Cfg>());
      }
    });
  }
}

template <typename Cfg>
template <typename SideCfg>
void FaultConfigBoundary<Cfg>::imposeSide(std::size_t face, std::size_t side) const {
  using SideReal = Real<SideCfg>;
  const auto& position = otherSides_[face][side];
  auto& layer = sides_->layer(position.color);
  const real* imposed = imposedStates_[side][face];
  SideReal* target = layer.template var<FaultSides::ImposedState>(SideCfg())[position.cell];

  if constexpr (TakesStateOfFace<Cfg, SideCfg>) {
    copyState<Cfg, SideCfg>(imposed, target);
  } else {
    const auto& sideGodunovData =
        layer.template var<FaultSides::GodunovData>(SideCfg())[position.cell];
    alignas(Alignment) real change[tensor::QInterpolated<Cfg>::size()];
    changeOfState<Cfg>(imposed, qInterpolated_[side][face], timeWeights_, change);

    [[maybe_unused]] alignas(Alignment) real trace[SolverOf<Cfg>::FaceTraceSize];
    [[maybe_unused]] alignas(Alignment) SideReal buffer[SolverOf<SideCfg>::FaceTraceSize];
    if constexpr (Cfg::ConvergenceOrder == SideCfg::ConvergenceOrder) {
      copyState<Cfg, SideCfg>(change, target);
    } else {
      // the change as a trace on the face, in the parametrisation of the plus side
      static const auto HostPool = seissol::Pool<Cfg>::host();
      dynamicRupture::kernel::faultStateTrace<Cfg> krnl;
      krnl.bindGlobals(HostPool);
      bindFaultRotation<Cfg>(krnl, godunovData_[face].dataTinvT);
      krnl.QInterpolated = change;
      krnl.faceTrace = trace;
      krnl.execute();
      evaluateAtPoints<SideCfg>(
          faultTraceIn<SideCfg, Cfg>(trace, buffer), 0, sideGodunovData, target);
    }

    // the state of the side itself, in the parametrisation of the side
    const auto* ofSide = layer.template var<FaultSides::IntegratedTrace>(SideCfg())[position.cell];
    alignas(Alignment) SideReal atPoints[tensor::QInterpolated<SideCfg>::size()];
    evaluateAtPoints<SideCfg>(ofSide, side, sideGodunovData, atPoints);
    addOwnState<SideCfg>(atPoints, target);

    if constexpr (Cfg::ConvergenceOrder < SideCfg::ConvergenceOrder) {
      // of what the face did not read of it, only the part that leaves the cell stays
      const auto* seen =
          faultTraceIn<SideCfg, Cfg>(faultTraceIn<Cfg, SideCfg>(ofSide, trace), buffer);
      alignas(Alignment) SideReal unseen[SolverOf<SideCfg>::FaceTraceSize];
      for (std::size_t i = 0; i < SolverOf<SideCfg>::FaceTraceSize; ++i) {
        unseen[i] = ofSide[i] - seen[i];
      }
      evaluateAtPoints<SideCfg>(unseen, side, sideGodunovData, atPoints);
      subtractIncoming<SideCfg>(
          atPoints,
          side,
          layer.template var<FaultSides::Absorption>(SideCfg())[position.cell],
          target);
    }
  }
}

template <typename Cfg>
void FaultConfigBoundary<Cfg>::impose(std::size_t face) const {
  for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
    if (otherSides_[face][side] == initializer::StoragePosition::NullPosition) {
      continue;
    }
    const auto config = faceInformation_[face].sideConfigs[side];
    dispatchConfig(config, [&](auto sideCfg) {
      using SideCfg = decltype(sideCfg);
      if constexpr (dr::FaultConvertible<Cfg, SideCfg>) {
        imposeSide<SideCfg>(face, side);
      } else {
        failWithoutConversion(configIdOf<Cfg>(), config);
      }
    });
  }
}

/// What the conversion of a trace of the configuration `SideCfg` into one of the configuration
/// `Cfg` takes (see faultTraceIn()).
template <typename Cfg, typename SideCfg>
PerformanceEstimate faultConversionMetrics() {
  if constexpr (SameFaultTraces<Cfg, SideCfg>) {
    return {};
  } else {
    const auto toCanonical = PerformanceEstimate::fromKernel<kernel::toCanonical<SideCfg>>();
    if constexpr (FamilyConvertible<Cfg, SideCfg>) {
      return toCanonical + PerformanceEstimate::fromKernel<kernel::fromCanonical<Cfg>>();
    } else {
      return toCanonical +
             PerformanceEstimate::fromKernel<kernel::fromFaultCanonical<Cfg>>(FamilyOf<SideCfg>);
    }
  }
}

template <typename Cfg>
PerformanceEstimate FaultConfigBoundary<Cfg>::metrics() const {
  using AtPoints = dynamicRupture::kernel::evaluateAndRotateTraceAtInterpolationPoints<Cfg>;
  PerformanceEstimate estimate;
  for (const auto face : faces_) {
    for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
      dispatchConfig(faceInformation_[face].sideConfigs[side], [&](auto sideCfg) {
        using SideCfg = decltype(sideCfg);
        if constexpr (dr::FaultConvertible<Cfg, SideCfg>) {
          // every point in time
          estimate += (PerformanceEstimate::fromKernel<kernel::faceDerivativesAtTime<SideCfg>>() +
                       faultConversionMetrics<Cfg, SideCfg>() +
                       PerformanceEstimate::fromKernel<AtPoints>(0)) *
                      dr::misc::TimeSteps<Cfg>;
          if constexpr (!TakesStateOfFace<Cfg, SideCfg>) {
            using AtPointsOfSide =
                dynamicRupture::kernel::evaluateAndRotateTraceAtInterpolationPoints<SideCfg>;
            if (otherSides_[face][side] != initializer::StoragePosition::NullPosition) {
              // the state of the side itself
              estimate += PerformanceEstimate::fromKernel<AtPointsOfSide>(0);
              if constexpr (Cfg::ConvergenceOrder != SideCfg::ConvergenceOrder) {
                // the change of it
                estimate += PerformanceEstimate::fromKernel<
                                dynamicRupture::kernel::faultStateTrace<Cfg>>() +
                            faultConversionMetrics<SideCfg, Cfg>() +
                            PerformanceEstimate::fromKernel<AtPointsOfSide>(0);
              }
              if constexpr (Cfg::ConvergenceOrder < SideCfg::ConvergenceOrder) {
                // what the face does not read of it
                estimate += faultConversionMetrics<Cfg, SideCfg>() +
                            faultConversionMetrics<SideCfg, Cfg>() +
                            PerformanceEstimate::fromKernel<AtPointsOfSide>(0);
              }
            }
          }
        }
      });
    }
  }
  return estimate;
}

#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template void faultTraceOfDofs<Cfg>(ConfigId, std::size_t, const void*, Real<Cfg>*);             \
  template void faultTraceAtTime<Cfg>(ConfigId, double, double, const void*, Real<Cfg>*);          \
  template class FaultConfigBoundary<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels
