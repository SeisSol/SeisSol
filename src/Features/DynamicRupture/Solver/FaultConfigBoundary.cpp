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
#include "Core/Common/Marker.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/configboundary.h"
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
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
#include <tuple>
#include <type_traits>
#include <utils/logger.h>
#include <vector>

#ifdef ACL_DEVICE
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Batch/Table.h"
#include "Features/DynamicRupture/Solver/TractionTraces.h"
#endif

namespace seissol::dr {

namespace {

/// How much there is to the Riemann problem of a medium at a fault (see faultConfig()).
constexpr int mediumRank(model::MaterialType type) {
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

/// What decides between two configurations: a face computes in the one with the larger value (see
/// faultConfig()).
constexpr auto precedenceOf(const ConfigValue& value, ConfigId config) {
  // the last entry only makes the choice the same whichever of the two is the plus side
  return std::tuple(mediumRank(value.materialType),
                    value.convergenceOrder,
                    value.precision == RealType::F64,
                    static_cast<int>(value.variant),
                    -static_cast<std::int64_t>(config));
}

/// Whether a face between cells of the configurations `Cfg` and `SideCfg` computes in `Cfg`.
template <typename Cfg, typename SideCfg>
constexpr bool ComputesIn = precedenceOf(SideCfg::Value, configIdOf<SideCfg>()) <=
                            precedenceOf(Cfg::Value, configIdOf<Cfg>());

} // namespace

ConfigId faultConfig(ConfigId plus, ConfigId minus) {
  return precedenceOf(configValue(plus), plus) < precedenceOf(configValue(minus), minus) ? minus
                                                                                         : plus;
}

bool faultConvertible(ConfigId first, ConfigId second) {
  return dispatchConfig(first, [&](auto firstCfg) {
    return dispatchConfig(second, [&](auto secondCfg) {
      return FaultConvertible<decltype(firstCfg), decltype(secondCfg)>;
    });
  });
}

bool deviceFaultConvertible(ConfigId first, ConfigId second) {
  return dispatchConfig(first, [&](auto firstCfg) {
    return dispatchConfig(second, [&](auto secondCfg) {
      return DeviceFaultConvertible<decltype(firstCfg), decltype(secondCfg)>;
    });
  });
}

} // namespace seissol::dr

namespace seissol::kernels {

namespace {

/// What a face of a fault hands a side in another configuration (see FaultConfigBoundary).
enum class Handover {
  /// the traction that it imposes, as a trace
  Traction,
  /// the state that it imposes, at its points
  State,
  /// the change of the state of the side, at its points
  Change,
  /// the change as a trace
  ChangeTrace,
  /// the change as a trace, and the side takes care of what the face does not see of its own one
  ChangeTraceAbsorbing
};

/// What a face in the configuration `Cfg` hands a side in the configuration `SideCfg`.
template <typename Cfg, typename SideCfg>
constexpr Handover HandoverTo = [] {
  if (FaultHandsTraction<Cfg> || FaultHandsTraction<SideCfg>) {
    // one of the two takes no more of a fault than the traction
    return Handover::Traction;
  }
  if (Cfg::ConvergenceOrder == SideCfg::ConvergenceOrder) {
    // at the same points; and also in the same form?
    return FaultSubtractsOwnTrace<Cfg> == FaultSubtractsOwnTrace<SideCfg> ? Handover::State
                                                                          : Handover::Change;
  }
  return Cfg::ConvergenceOrder < SideCfg::ConvergenceOrder ? Handover::ChangeTraceAbsorbing
                                                           : Handover::ChangeTrace;
}();

/// Whether a face in the configuration `Cfg` does not see all of the trace of a side in the
/// configuration `SideCfg`.
template <typename Cfg, typename SideCfg>
constexpr bool MissesPartOf = Cfg::ConvergenceOrder < SideCfg::ConvergenceOrder;

/// Whether the trace of such a side over the step takes part in what the face hands it.
template <typename Cfg, typename SideCfg>
constexpr bool HandoverTakesOwnTrace =
    HandoverTo<Cfg, SideCfg> == Handover::Traction
        ? MissesPartOf<Cfg, SideCfg> || !FaultHandsTraction<SideCfg>
        : HandoverTo<Cfg, SideCfg> != Handover::State;

/// Whether a face in the configuration `Cfg` can have a side in another configuration, on the host
/// and on a device: only then are there kernels that read its sides one by one.
template <typename Cfg>
constexpr bool MeetsConfigs =
    std::ranges::any_of(generated::ConfigBoundaryKernels<Cfg>::FaultHost, std::identity{});
template <typename Cfg>
constexpr bool MeetsConfigsOnDevice =
    std::ranges::any_of(generated::ConfigBoundaryKernels<Cfg>::FaultDevice, std::identity{});

/// Whether such a face can have a side in the configuration `SideCfg`; one in `Cfg` itself lies
/// opposite a side in another one.
template <typename Cfg, typename SideCfg>
constexpr bool ReadsSide =
    MeetsConfigs<Cfg> && dr::FaultConvertible<Cfg, SideCfg> && dr::ComputesIn<Cfg, SideCfg>;

/// Whether such a side is one in another configuration, which the face hands something.
template <typename Cfg, typename SideCfg>
constexpr bool TakesHandover = ReadsSide<Cfg, SideCfg> && !std::is_same_v<Cfg, SideCfg>;

// (a build whose configurations all convert into each other never asks for it)
[[maybe_unused]] void failWithoutConversion(ConfigId from, ConfigId into) {
  // checkConfigBoundaries admits only the faults between configurations that convert
  logError() << "No conversion from the configuration" << configName(configValue(from)) << "into"
             << configName(configValue(into)) << "was generated.";
}

/// The same for a device.
template <typename Cfg, typename SideCfg>
constexpr bool TakesHandoverOnDevice =
    TakesHandover<Cfg, SideCfg> && dr::DeviceFaultConvertible<Cfg, SideCfg>;

/// Whether the batches of the device read a side in the configuration `SideCfg`: one in another
/// configuration; and where the friction law takes the load of both sides, the sum of what each
/// adds to it (FaultHandsTraction), also the other side of such a face.
template <typename Cfg, typename SideCfg>
constexpr bool ReadsSideOnDevice = TakesHandoverOnDevice<Cfg, SideCfg> ||
                                   (std::is_same_v<Cfg, SideCfg> && ReadsSide<Cfg, SideCfg> &&
                                    MeetsConfigsOnDevice<Cfg> && FaultHandsTraction<Cfg>);

/// Whether the face `face` of the configuration `Cfg` has a side in another one.
template <typename Cfg>
bool hasOtherConfig(const DRFaceInformation& face) {
  return std::ranges::any_of(face.sideConfigs,
                             [](ConfigId config) { return config != configIdOf<Cfg>(); });
}

/// The bytes of a trace of the configuration `Cfg`, of one in its canonical form, and of the state
/// that its faces hand a side at their points, in the scratch memory on the device.
template <typename Cfg>
constexpr std::size_t TraceBytes =
    configboundary::alignScratch(SolverOf<Cfg>::FaceTraceSize * sizeof(Real<Cfg>));
template <typename Cfg>
constexpr std::size_t CanonicalBytes =
    configboundary::alignScratch(tensor::canonicalTrace<Cfg>::size() * sizeof(CanonicalReal<Cfg>));
template <typename Cfg>
constexpr std::size_t StateBytes =
    configboundary::alignScratch(size<tensor::faultState<Cfg>>() * sizeof(CanonicalReal<Cfg>));

/// The bytes of scratch memory on the device of a side in the configuration `SideCfg` of a face in
/// the configuration `Cfg`: for what the face reads of it at every point in time, and then, in the
/// same memory, for what the face hands it.
template <typename Cfg, typename SideCfg>
constexpr std::size_t SideBytes = [] {
  if constexpr (std::is_same_v<Cfg, SideCfg>) {
    return dr::misc::TimeSteps<Cfg> * TraceBytes<Cfg>;
  } else {
    return std::max(dr::misc::TimeSteps<Cfg> *
                        (TraceBytes<SideCfg> + CanonicalBytes<SideCfg> + TraceBytes<Cfg>),
                    3 * TraceBytes<SideCfg> + CanonicalBytes<SideCfg> + 2 * TraceBytes<Cfg> +
                        2 * CanonicalBytes<Cfg> + StateBytes<Cfg>);
  }
}();

/// Hands out the scratch memory of a side, from `start` on.
class SideScratch {
  public:
  explicit SideScratch(std::uint8_t* start) : next_(start) {}

  template <typename RealT>
  RealT* take(std::size_t bytes) {
    auto* region = reinterpret_cast<RealT*>(next_);
    next_ += bytes;
    return region;
  }

  private:
  std::uint8_t* next_;
};

/// The batches of the sides of the faces in another configuration, and their variables. The traces
/// of what a face reads are in the order of the points in time, and of the sides at each of them.
struct SideBatches {
  struct ReadTag {};
  static constexpr recording::KernelName<ReadTag> Read{};
  struct ImposeTag {};
  static constexpr recording::KernelName<ImposeTag> Impose{};

  /// The batch of `kernel` for the sides `side` (0 plus, 1 minus) in the configuration `config`.
  template <typename Tag>
  static recording::ConditionalKey
      key(recording::KernelName<Tag> kernel, ConfigId config, std::size_t side) {
    return recording::ConditionalKey(*kernel, *recording::ComputationKind::None, config, side);
  }

  //! the traces of the time derivatives that the side wrote
  struct DerivativesTag {};
  static constexpr recording::BatchVariable<DerivativesTag> Derivatives{};
  //! the traces in the configuration of the side, evaluated from them or converted
  struct TraceOfSideTag {};
  static constexpr recording::BatchVariable<TraceOfSideTag> TraceOfSide{};
  struct CanonicalOfSideTag {};
  static constexpr recording::BatchVariable<CanonicalOfSideTag> CanonicalOfSide{};
  //! the one that it wrote itself, over the step
  struct OwnTraceTag {};
  static constexpr recording::BatchVariable<OwnTraceTag> OwnTrace{};
  //! the traces in the configuration of the face
  struct TraceOfFaceTag {};
  static constexpr recording::BatchVariable<TraceOfFaceTag> TraceOfFace{};
  struct CanonicalOfFaceTag {};
  static constexpr recording::BatchVariable<CanonicalOfFaceTag> CanonicalOfFace{};
  //! the states that the friction law reads of the side; or its load at the points in time, and the
  //! matrix from the trace to what the side adds to it (FaultHandsTraction)
  struct StateReadTag {};
  static constexpr recording::BatchVariable<StateReadTag> StateRead{};
  struct LoadTag {};
  static constexpr recording::BatchVariable<LoadTag> Load{};
  struct LoadMatrixTag {};
  static constexpr recording::BatchVariable<LoadMatrixTag> LoadMatrix{};
  //! the state that it imposes on the side, in the configuration of the face, then what goes over
  //! of it at the points, and then in the configuration of the side
  struct StateOfFaceTag {};
  static constexpr recording::BatchVariable<StateOfFaceTag> StateOfFace{};
  struct StateTag {};
  static constexpr recording::BatchVariable<StateTag> State{};
  struct StateOfSideTag {};
  static constexpr recording::BatchVariable<StateOfSideTag> StateOfSide{};
  //! the rotations into the coordinates of the fault, of the face and of the side
  struct RotationOfFaceTag {};
  static constexpr recording::BatchVariable<RotationOfFaceTag> RotationOfFace{};
  struct RotationOfSideTag {};
  static constexpr recording::BatchVariable<RotationOfSideTag> RotationOfSide{};
  //! the FaultAbsorption of the side
  struct ImpedanceTag {};
  static constexpr recording::BatchVariable<ImpedanceTag> Impedance{};
  struct AdmittanceTag {};
  static constexpr recording::BatchVariable<AdmittanceTag> Admittance{};
};

/// The constants of the kernels of the configuration `Cfg` on the host.
template <typename Cfg>
const auto& hostPool() {
  static const auto Pool = seissol::Pool<Cfg>::host();
  return Pool;
}

/// Hands the kernel `krnl` of a face in the configuration `Cfg` what the friction law imposed on a
/// side, `imposed`, and what it read of it at its points in time, `read` (QInterpolatedTimeArray),
/// with their weights `weights`: pointers, or a table of them for a batch.
template <typename Cfg, typename KernelT, typename PtrT>
void bindStates(KernelT& krnl, PtrT imposed, PtrT read, const std::vector<double>& weights) {
  krnl.imposedState = imposed;
  for (std::size_t point = 0; point < dr::misc::TimeSteps<Cfg>; ++point) {
    const auto offset = point * tensor::QInterpolated<Cfg>::size();
    if constexpr (std::is_same_v<PtrT, const Real<Cfg>*>) {
      krnl.QDR(point) = read + offset;
    } else {
      krnl.QDR(point) = read;
      krnl.extraOffset_QDR(point) = offset;
    }
    krnl.faultWeight(point) = static_cast<Real<Cfg>>(weights[point]);
  }
}

#ifdef ACL_DEVICE
/// faultTraceIn() for the `count` traces `traces` of a batch on the device, whose canonical forms
/// go to `canonical` in between: `converted`.
template <typename Cfg, typename SideCfg>
void faultTracesIn(GlobalDataStore& globalData,
                   const Real<SideCfg>** traces,
                   CanonicalReal<SideCfg>** canonical,
                   Real<Cfg>** converted,
                   std::size_t count,
                   seissol::parallel::runtime::StreamRuntime& runtime) {
  static_assert(std::is_same_v<CanonicalReal<Cfg>, CanonicalReal<SideCfg>>);
  toCanonicalTraces<SideCfg>(
      globalData.onDevice<SideCfg>(), traces, canonical, count, runtime.stream());
  const auto** toRead = const_cast<const CanonicalReal<SideCfg>**>(canonical);
  if constexpr (FamilyConvertible<Cfg, SideCfg>) {
    fromCanonicalTraces<Cfg>(
        globalData.onDevice<Cfg>(), toRead, converted, count, runtime.stream());
  } else {
    constexpr auto Family = FamilyOf<SideCfg>;
    kernel::gpu_fromFaultCanonical<Cfg> krnl;
    krnl.bindGlobals(globalData.onDevice<Cfg>());
    krnl.coupledCanonicalTrace(Family) = toRead;
    krnl.faceTraceNeighbor = converted;
    executeBatched(krnl, count, runtime.stream(), Family);
  }
}
#endif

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

      alignas(Alignment) SideReal ofSide[SolverOf<SideCfg>::FaceTraceSize];
      kernel::faceTrace<SideCfg> krnl;
      krnl.bindGlobals(hostPool<SideCfg>());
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
      faultLoad_(faces.var<seissol::DynamicRupture::FaultLoad>(Cfg())),
      imposedStates_{faces.var<seissol::DynamicRupture::ImposedStatePlus>(Cfg()),
                     faces.var<seissol::DynamicRupture::ImposedStateMinus>(Cfg())},
      tractionTraces_(faces.var<seissol::DynamicRupture::TractionTraces>(Cfg())) {
  for (std::size_t face = 0; face < faces.size(); ++face) {
    if (hasOtherConfig<Cfg>(faceInformation_[face])) {
      faces_.push_back(face);
      contains_[face] = true;
      for (const auto config : faceInformation_[face].sideConfigs) {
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
  for (auto& ofConfig : coefficients_) {
    // (no structured binding: Clang 18 lets no lambda capture one where OpenMP is on)
    auto& coefficients = ofConfig.second;
    dispatchConfig(ofConfig.first, [&](auto sideCfg) {
      using SideCfg = decltype(sideCfg);
      SideCoefficients<SideCfg> ofSide;
      ofSide.atPoints = timeBasis<SideCfg>().collocate(timePoints, timestep);
      ofSide.integral = weightedSum(ofSide.atPoints, timeWeights);
      coefficients = ofSide;
    });
  }
}

template <typename Cfg>
template <typename SideCfg>
void FaultConfigBoundary<Cfg>::interpolateSide(std::size_t face, std::size_t side) const {
  using SideReal = Real<SideCfg>;
  const auto& coefficients = coefficientsOf<SideCfg>();
  const auto* derivatives = static_cast<const SideReal*>(timeDerivatives_[side][face]);
  assert(derivatives != nullptr);

  alignas(Alignment) SideReal ofSide[SolverOf<SideCfg>::FaceTraceSize];
  alignas(Alignment) real buffer[SolverOf<Cfg>::FaceTraceSize];
  Time<SideCfg> timeKernel;
  std::conditional_t<FaultHandsTraction<Cfg>,
                     dynamicRupture::kernel::faultLoadOfSide<Cfg>,
                     dynamicRupture::kernel::evaluateAndRotateTraceAtInterpolationPoints<Cfg>>
      atPoints;
  atPoints.bindGlobals(hostPool<Cfg>());
  if constexpr (FaultHandsTraction<Cfg>) {
    atPoints.faultLoadMatrix(side) = godunovData_[face].loadMatrices[side];
  } else {
    bindFaultRotation<Cfg>(atPoints, godunovData_[face].dataTinvT);
  }
  for (std::size_t point = 0; point < dr::misc::TimeSteps<Cfg>; ++point) {
    timeKernel.evaluateTrace(coefficients.atPoints[point], derivatives, ofSide);
    // the conversion keeps the parametrisation of the side
    atPoints.faceTraceNeighbor = faultTraceIn<Cfg, SideCfg>(ofSide, buffer);
    if constexpr (FaultHandsTraction<Cfg>) {
      atPoints.faultLoad = faultLoad_[face][point];
    } else {
      atPoints.QInterpolated = qInterpolated_[side][face][point];
    }
    atPoints.execute(side);
  }
}

template <typename Cfg>
void FaultConfigBoundary<Cfg>::interpolate(std::size_t face) const {
  // (the plus side first: the other one adds to its load)
  for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
    const auto config = faceInformation_[face].sideConfigs[side];
    dispatchConfig(config, [&](auto sideCfg) {
      using SideCfg = decltype(sideCfg);
      if constexpr (ReadsSide<Cfg, SideCfg>) {
        interpolateSide<SideCfg>(face, side);
      } else {
        failWithoutConversion(config, configIdOf<Cfg>());
      }
    });
  }
}

template <typename Cfg>
template <typename SideCfg>
void FaultConfigBoundary<Cfg>::handTraction(std::size_t face, std::size_t side) const {
  using SideReal = Real<SideCfg>;
  const auto& position = otherSides_[face][side];
  auto& layer = sides_->layer(position.color);

  // the trace that the side would read of a neighbor in the configuration of the face
  alignas(Alignment) real ofState[FaultHandsTraction<Cfg> ? 1 : SolverOf<Cfg>::FaceTraceSize];
  const real* ofFace = ofState;
  if constexpr (FaultHandsTraction<Cfg>) {
    ofFace = tractionTraces_[face][side];
  } else {
    dynamicRupture::kernel::tractionTraceOfState<Cfg> krnl;
    krnl.bindGlobals(hostPool<Cfg>());
    bindFaultRotation<Cfg>(krnl, godunovData_[face].dataTinvT);
    krnl.imposedState = imposedStates_[side][face];
    krnl.faceTrace = ofState;
    krnl.execute(side);
  }
  alignas(Alignment) SideReal buffer[SolverOf<SideCfg>::FaceTraceSize];
  const auto* converted = faultTraceIn<SideCfg, Cfg>(ofFace, buffer);

  // the trace of the side over the step, integrated as the friction law integrates, and what the
  // face saw of it
  [[maybe_unused]] alignas(Alignment) SideReal own[SolverOf<SideCfg>::FaceTraceSize];
  [[maybe_unused]] alignas(Alignment) real ownInFace[SolverOf<Cfg>::FaceTraceSize];
  [[maybe_unused]] alignas(Alignment) SideReal seenBuffer[SolverOf<SideCfg>::FaceTraceSize];
  const SideReal* seen = own;
  if constexpr (HandoverTakesOwnTrace<Cfg, SideCfg>) {
    Time<SideCfg> timeKernel;
    timeKernel.evaluateTrace(coefficientsOf<SideCfg>().integral,
                             static_cast<const SideReal*>(timeDerivatives_[side][face]),
                             own);
  }
  if constexpr (MissesPartOf<Cfg, SideCfg>) {
    seen = faultTraceIn<SideCfg, Cfg>(faultTraceIn<Cfg, SideCfg>(own, ownInFace), seenBuffer);
  }

  const auto& godunovData = layer.template var<FaultSides::GodunovData>(SideCfg())[position.cell];
  [[maybe_unused]] const auto& absorption =
      layer.template var<FaultSides::Absorption>(SideCfg())[position.cell];
  if constexpr (FaultHandsTraction<SideCfg>) {
    SideReal* target =
        layer.template var<FaultSides::TractionTraces>(SideCfg())[position.cell][side];
    std::copy_n(converted, SolverOf<SideCfg>::FaceTraceSize, target);
    if constexpr (MissesPartOf<Cfg, SideCfg>) {
      dynamicRupture::kernel::outgoingTraction<SideCfg> krnl;
      krnl.bindGlobals(hostPool<SideCfg>());
      bindFaultRotation<SideCfg>(krnl, godunovData.dataTinvT);
      krnl.tractionRotation = godunovData.tractionRotation;
      krnl.faceTrace = own;
      krnl.faceTraceSeen = seen;
      krnl.faultImpedance = absorption.impedance;
      krnl.tractionTrace(side) = target;
      krnl.execute(side);
    }
  } else {
    dynamicRupture::kernel::stateOfTractionTrace<SideCfg> krnl;
    krnl.bindGlobals(hostPool<SideCfg>());
    bindFaultRotation<SideCfg>(krnl, godunovData.dataTinvT);
    krnl.faceTraceNeighbor = converted;
    krnl.faceTrace = own;
    krnl.faceTraceSeen = seen;
    krnl.faultImpedance = absorption.impedance;
    krnl.faultAdmittance = absorption.admittance;
    krnl.imposedState = layer.template var<FaultSides::ImposedState>(SideCfg())[position.cell];
    krnl.execute(side);
  }
}

template <typename Cfg>
template <typename SideCfg>
void FaultConfigBoundary<Cfg>::handState(std::size_t face, std::size_t side) const {
  using SideReal = Real<SideCfg>;
  constexpr auto Kind = HandoverTo<Cfg, SideCfg>;
  const auto& position = otherSides_[face][side];
  auto& layer = sides_->layer(position.color);
  const real* imposed = imposedStates_[side][face];
  const real* read = &qInterpolated_[side][face][0][0];
  SideReal* target = layer.template var<FaultSides::ImposedState>(SideCfg())[position.cell];
  const SideReal* sideRotation =
      layer.template var<FaultSides::GodunovData>(SideCfg())[position.cell].dataTinvT;

  // the trace of the side over the step, integrated as the friction law integrates
  [[maybe_unused]] alignas(Alignment) SideReal own[SolverOf<SideCfg>::FaceTraceSize];
  if constexpr (Kind != Handover::State) {
    Time<SideCfg> timeKernel;
    timeKernel.evaluateTrace(coefficientsOf<SideCfg>().integral,
                             static_cast<const SideReal*>(timeDerivatives_[side][face]),
                             own);
  }

  if constexpr (Kind == Handover::State || Kind == Handover::Change) {
    static_assert(tensor::faultState<Cfg>::size() >= tensor::faultState<SideCfg>::size());
    alignas(Alignment) CanonicalReal<Cfg> state[tensor::faultState<Cfg>::size()];
    if constexpr (Kind == Handover::State) {
      dynamicRupture::kernel::toFaultState<Cfg> ofFace;
      ofFace.bindGlobals(hostPool<Cfg>());
      ofFace.imposedState = imposed;
      ofFace.faultState = state;
      ofFace.execute();

      dynamicRupture::kernel::fromFaultState<SideCfg> ofSide;
      ofSide.bindGlobals(hostPool<SideCfg>());
      ofSide.faultState = state;
      ofSide.imposedState = target;
      ofSide.execute();
    } else {
      dynamicRupture::kernel::toFaultChange<Cfg> ofFace;
      ofFace.bindGlobals(hostPool<Cfg>());
      bindStates<Cfg>(ofFace, imposed, read, timeWeights_);
      ofFace.faultState = state;
      ofFace.execute();

      dynamicRupture::kernel::fromFaultChange<SideCfg> ofSide;
      ofSide.bindGlobals(hostPool<SideCfg>());
      bindFaultRotation<SideCfg>(ofSide, sideRotation);
      ofSide.faultState = state;
      ofSide.faceTrace = own;
      ofSide.imposedState = target;
      ofSide.execute(side);
    }
  } else {
    alignas(Alignment) real trace[SolverOf<Cfg>::FaceTraceSize];
    dynamicRupture::kernel::toFaultChangeTrace<Cfg> ofFace;
    ofFace.bindGlobals(hostPool<Cfg>());
    bindStates<Cfg>(ofFace, imposed, read, timeWeights_);
    bindFaultRotation<Cfg>(ofFace, godunovData_[face].dataTinvT);
    ofFace.faceTrace = trace;
    ofFace.execute();

    alignas(Alignment) SideReal buffer[SolverOf<SideCfg>::FaceTraceSize];
    const auto* change = faultTraceIn<SideCfg, Cfg>(trace, buffer);
    const auto imposeOnSide = [&](auto&& ofSide) {
      ofSide.bindGlobals(hostPool<SideCfg>());
      bindFaultRotation<SideCfg>(ofSide, sideRotation);
      ofSide.faceTraceNeighbor = change;
      ofSide.faceTrace = own;
      ofSide.imposedState = target;
      ofSide.execute(side);
    };
    if constexpr (Kind == Handover::ChangeTrace) {
      imposeOnSide(dynamicRupture::kernel::fromFaultChangeTrace<SideCfg>{});
    } else {
      // what the face saw of the trace of the side
      alignas(Alignment) real ownInFace[SolverOf<Cfg>::FaceTraceSize];
      alignas(Alignment) SideReal seen[SolverOf<SideCfg>::FaceTraceSize];
      const auto& absorption = layer.template var<FaultSides::Absorption>(SideCfg())[position.cell];
      dynamicRupture::kernel::fromFaultChangeTraceAbsorbing<SideCfg> ofSide;
      ofSide.faceTraceSeen =
          faultTraceIn<SideCfg, Cfg>(faultTraceIn<Cfg, SideCfg>(own, ownInFace), seen);
      ofSide.faultImpedance = absorption.impedance;
      ofSide.faultAdmittance = absorption.admittance;
      imposeOnSide(ofSide);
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
      if constexpr (!TakesHandover<Cfg, SideCfg>) {
        failWithoutConversion(configIdOf<Cfg>(), config);
      } else if constexpr (HandoverTo<Cfg, SideCfg> == Handover::Traction) {
        handTraction<SideCfg>(face, side);
      } else {
        handState<SideCfg>(face, side);
      }
    });
  }
}

template <typename Cfg>
std::size_t FaultConfigBoundary<Cfg>::scratchBytes(seissol::DynamicRupture::Layer& faces) {
  const auto* faceInformation = faces.var<seissol::DynamicRupture::FaceInformation>();
  std::size_t bytes = 0;
  for (std::size_t face = 0; face < faces.size(); ++face) {
    if (!hasOtherConfig<Cfg>(faceInformation[face])) {
      continue;
    }
    for (const auto config : faceInformation[face].sideConfigs) {
      bytes += dispatchConfig(config, [](auto sideCfg) -> std::size_t {
        using SideCfg = decltype(sideCfg);
        if constexpr (ReadsSideOnDevice<Cfg, SideCfg>) {
          return SideBytes<Cfg, SideCfg>;
        } else {
          return 0;
        }
      });
    }
  }
  return bytes;
}

template <typename Cfg>
void FaultConfigBoundary<Cfg>::record(seissol::DynamicRupture::Layer& faces,
                                      FaultSides::Storage& sides) {
  auto* scratch =
      faces.var<seissol::DynamicRupture::SidesOnDevice>(initializer::AllocationPlace::Device);
  for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
    forEachConfig([&](auto sideCfg) {
      using SideCfg = decltype(sideCfg);
      if constexpr (ReadsSideOnDevice<Cfg, SideCfg>) {
        scratch = recordSides<SideCfg>(faces, sides, side, scratch);
      }
    });
  }
}

template <typename Cfg>
template <typename SideCfg>
std::uint8_t* FaultConfigBoundary<Cfg>::recordSides(seissol::DynamicRupture::Layer& faces,
                                                    FaultSides::Storage& sides,
                                                    std::size_t side,
                                                    std::uint8_t* scratch) {
  using initializer::AllocationPlace;
  using SideReal = Real<SideCfg>;
  using Canonical = CanonicalReal<Cfg>;
  constexpr auto TimeSteps = dr::misc::TimeSteps<Cfg>;

  const auto* faceInformation = faces.var<seissol::DynamicRupture::FaceInformation>();
  const auto* otherSides = faces.var<seissol::DynamicRupture::OtherSides>();
  std::vector<std::size_t> facesOfBatch;
  for (std::size_t face = 0; face < faces.size(); ++face) {
    if (faceInformation[face].sideConfigs[side] == configIdOf<SideCfg>() &&
        hasOtherConfig<Cfg>(faceInformation[face])) {
      facesOfBatch.push_back(face);
    }
  }
  if (facesOfBatch.empty()) {
    return scratch;
  }

  // what the faces have on the device
  void* const* derivativesOfFaces =
      side == 0 ? faces.var<seissol::DynamicRupture::TimeDerivativePlusDevice>()
                : faces.var<seissol::DynamicRupture::TimeDerivativeMinusDevice>();
  auto* godunovData =
      faces.var<seissol::DynamicRupture::GodunovData>(Cfg(), AllocationPlace::Device);
  const auto statesRead = [&] {
    return side == 0
               ? faces.var<seissol::DynamicRupture::QInterpolatedPlus>(Cfg(),
                                                                       AllocationPlace::Device)
               : faces.var<seissol::DynamicRupture::QInterpolatedMinus>(Cfg(),
                                                                        AllocationPlace::Device);
  };

  {
    const auto count = facesOfBatch.size();
    std::vector<SideReal*> derivatives(count);
    std::vector<SideReal*> tracesOfSide(TimeSteps * count);
    std::vector<real*> read(TimeSteps * count);
    std::vector<real*> operators(TimeSteps * count);
    for (std::size_t i = 0; i < count; ++i) {
      const auto face = facesOfBatch[i];
      SideScratch ofSide(scratch + i * SideBytes<Cfg, SideCfg>);
      derivatives[i] = static_cast<SideReal*>(derivativesOfFaces[face]);
      for (std::size_t point = 0; point < TimeSteps; ++point) {
        const auto element = point * count + i;
        tracesOfSide[element] = ofSide.take<SideReal>(TraceBytes<SideCfg>);
        if constexpr (FaultHandsTraction<Cfg>) {
          read[element] = faces.var<seissol::DynamicRupture::FaultLoad>(
              Cfg(), AllocationPlace::Device)[face][point];
          operators[element] = godunovData[face].loadMatrices[side];
        } else {
          read[element] = statesRead()[face][point];
          operators[element] = godunovData[face].dataTinvT;
        }
      }
    }
    auto& batch = faces.getConditionalTable()[SideBatches::key(
        SideBatches::Read, configIdOf<SideCfg>(), side)];
    batch.set(SideBatches::Derivatives, derivatives);
    batch.set(SideBatches::TraceOfSide, tracesOfSide);
    if constexpr (!std::is_same_v<Cfg, SideCfg>) {
      // the way of the traces into the configuration of the face, behind those of the side
      std::vector<Canonical*> canonicalOfSide(TimeSteps * count);
      std::vector<real*> tracesOfFace(TimeSteps * count);
      for (std::size_t i = 0; i < count; ++i) {
        SideScratch ofSide(scratch + i * SideBytes<Cfg, SideCfg> + TimeSteps * TraceBytes<SideCfg>);
        for (std::size_t point = 0; point < TimeSteps; ++point) {
          canonicalOfSide[point * count + i] = ofSide.take<Canonical>(CanonicalBytes<SideCfg>);
          tracesOfFace[point * count + i] = ofSide.take<real>(TraceBytes<Cfg>);
        }
      }
      batch.set(SideBatches::CanonicalOfSide, canonicalOfSide);
      batch.set(SideBatches::TraceOfFace, tracesOfFace);
    }
    if constexpr (FaultHandsTraction<Cfg>) {
      batch.set(SideBatches::Load, read);
      batch.set(SideBatches::LoadMatrix, operators);
    } else {
      batch.set(SideBatches::StateRead, read);
      batch.set(SideBatches::RotationOfFace, operators);
    }
  }

  // The cell of a side on another rank gets what it takes from the face there. Two traces go from
  // the face to a side of which it does not see all, the second one behind the first ones of all
  // sides: the traction or the change, and what the face sees of the own trace of the side.
  std::vector<std::size_t> imposing;
  for (std::size_t i = 0; i < facesOfBatch.size(); ++i) {
    if (otherSides[facesOfBatch[i]][side] != initializer::StoragePosition::NullPosition) {
      imposing.push_back(i);
    }
  }
  if constexpr (TakesHandoverOnDevice<Cfg, SideCfg>) {
    if (imposing.empty()) {
      return scratch + facesOfBatch.size() * SideBytes<Cfg, SideCfg>;
    }
    constexpr auto Kind = HandoverTo<Cfg, SideCfg>;
    constexpr bool HandsTrace = Kind != Handover::State && Kind != Handover::Change;
    constexpr bool Absorbs = HandsTrace && MissesPartOf<Cfg, SideCfg>;
    constexpr std::size_t TraceCount = Absorbs ? 2 : 1;
    const auto count = imposing.size();
    std::vector<SideReal*> derivatives(count);
    std::vector<SideReal*> own(count);
    std::vector<Canonical*> canonicalOfSide(count);
    std::vector<real*> tracesOfFace(TraceCount * count);
    std::vector<Canonical*> canonicalOfFace(TraceCount * count);
    std::vector<SideReal*> tracesOfSide(TraceCount * count);
    std::vector<Canonical*> states(count);
    std::vector<real*> read(count);
    std::vector<real*> imposed(count);
    std::vector<real*> rotationsOfFace(count);
    std::vector<SideReal*> targets(count);
    std::vector<SideReal*> rotationsOfSide(count);
    std::vector<SideReal*> impedances(count);
    std::vector<SideReal*> admittances(count);
    for (std::size_t i = 0; i < count; ++i) {
      const auto face = facesOfBatch[imposing[i]];
      SideScratch ofSide(scratch + imposing[i] * SideBytes<Cfg, SideCfg>);
      derivatives[i] = static_cast<SideReal*>(derivativesOfFaces[face]);
      own[i] = ofSide.take<SideReal>(TraceBytes<SideCfg>);
      canonicalOfSide[i] = ofSide.take<Canonical>(CanonicalBytes<SideCfg>);
      states[i] = ofSide.take<Canonical>(StateBytes<Cfg>);
      for (std::size_t trace = 0; trace < TraceCount; ++trace) {
        const auto element = trace * count + i;
        tracesOfFace[element] = ofSide.take<real>(TraceBytes<Cfg>);
        canonicalOfFace[element] = ofSide.take<Canonical>(CanonicalBytes<Cfg>);
        tracesOfSide[element] = ofSide.take<SideReal>(TraceBytes<SideCfg>);
      }
      read[i] = statesRead()[face][0];
      imposed[i] = side == 0 ? faces.var<seissol::DynamicRupture::ImposedStatePlus>(
                                   Cfg(), AllocationPlace::Device)[face]
                             : faces.var<seissol::DynamicRupture::ImposedStateMinus>(
                                   Cfg(), AllocationPlace::Device)[face];
      rotationsOfFace[i] = godunovData[face].dataTinvT;

      const auto& position = otherSides[face][side];
      auto& layer = sides.layer(position.color);
      targets[i] = layer.template var<FaultSides::ImposedState>(
          SideCfg(), AllocationPlace::Device)[position.cell];
      rotationsOfSide[i] = layer
                               .template var<FaultSides::GodunovData>(
                                   SideCfg(), AllocationPlace::Device)[position.cell]
                               .dataTinvT;
      auto& absorption = layer.template var<FaultSides::Absorption>(
          SideCfg(), AllocationPlace::Device)[position.cell];
      impedances[i] = absorption.impedance;
      admittances[i] = absorption.admittance;

      // the traces of the traction that a cell reads next to a fault
      if constexpr (Kind == Handover::Traction && FaultHandsTraction<Cfg>) {
        tracesOfFace[i] = faces.var<seissol::DynamicRupture::TractionTraces>(
            Cfg(), AllocationPlace::Device)[face][side];
      }
      if constexpr (Kind == Handover::Traction && FaultHandsTraction<SideCfg>) {
        tracesOfSide[i] = layer.template var<FaultSides::TractionTraces>(
            SideCfg(), AllocationPlace::Device)[position.cell][side];
      }
    }

    auto& batch = faces.getConditionalTable()[SideBatches::key(
        SideBatches::Impose, configIdOf<SideCfg>(), side)];
    if constexpr (!FaultHandsTraction<Cfg>) {
      batch.set(SideBatches::StateOfFace, imposed);
    }
    if constexpr (!FaultHandsTraction<SideCfg>) {
      batch.set(SideBatches::StateOfSide, targets);
    }
    if constexpr (HandsTrace) {
      if constexpr (!FaultHandsTraction<Cfg>) {
        batch.set(SideBatches::RotationOfFace, rotationsOfFace);
      }
      batch.set(SideBatches::TraceOfFace, tracesOfFace);
      batch.set(SideBatches::CanonicalOfFace, canonicalOfFace);
      batch.set(SideBatches::TraceOfSide, tracesOfSide);
    } else {
      batch.set(SideBatches::State, states);
    }
    if constexpr (HandoverTakesOwnTrace<Cfg, SideCfg>) {
      batch.set(SideBatches::Derivatives, derivatives);
      batch.set(SideBatches::OwnTrace, own);
      batch.set(SideBatches::RotationOfSide, rotationsOfSide);
      if constexpr (Kind != Handover::Traction) {
        batch.set(SideBatches::StateRead, read);
      }
    }
    if constexpr (Absorbs) {
      batch.set(SideBatches::CanonicalOfSide, canonicalOfSide);
    }
    if constexpr (Absorbs || (Kind == Handover::Traction && !FaultHandsTraction<SideCfg>)) {
      batch.set(SideBatches::Impedance, impedances);
      if constexpr (!FaultHandsTraction<SideCfg>) {
        batch.set(SideBatches::Admittance, admittances);
      }
    }
  }
  return scratch + facesOfBatch.size() * SideBytes<Cfg, SideCfg>;
}

template <typename Cfg>
void FaultConfigBoundary<Cfg>::interpolateBatched(
    SEISSOL_GPU_PARAM recording::ConditionalTable& table,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) const {
#ifdef ACL_DEVICE
  forEachBatch(SideBatches::Read, table, [&](auto sideCfg, auto& batch, std::size_t side) {
    interpolateBatch<decltype(sideCfg)>(batch, side, runtime);
  });
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
void FaultConfigBoundary<Cfg>::imposeBatched(
    SEISSOL_GPU_PARAM recording::ConditionalTable& table,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) const {
#ifdef ACL_DEVICE
  forEachBatch(SideBatches::Impose, table, [&](auto sideCfg, auto& batch, std::size_t side) {
    using SideCfg = decltype(sideCfg);
    if constexpr (TakesHandoverOnDevice<Cfg, SideCfg>) {
      if constexpr (HandoverTo<Cfg, SideCfg> == Handover::Traction) {
        handTractionBatch<SideCfg>(batch, side, runtime);
      } else {
        handStateBatch<SideCfg>(batch, side, runtime);
      }
    }
  });
#else
  logError() << "No GPU implementation provided";
#endif
}

#ifdef ACL_DEVICE
template <typename Cfg>
template <typename KernelNameT, typename F>
void FaultConfigBoundary<Cfg>::forEachBatch(KernelNameT kernel,
                                            recording::ConditionalTable& table,
                                            const F& function) const {
  assert(globalData_ != nullptr);
  // (all plus sides first: the minus sides add to their loads)
  for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
    for (const auto& entry : coefficients_) {
      const auto config = entry.first;
      const auto batch = table.find(SideBatches::key(kernel, config, side));
      if (batch == table.end()) {
        continue;
      }
      dispatchConfig(config, [&](auto sideCfg) {
        if constexpr (ReadsSideOnDevice<Cfg, decltype(sideCfg)>) {
          function(sideCfg, batch->second, side);
        }
      });
    }
  }
}

template <typename Cfg>
template <typename SideCfg>
void FaultConfigBoundary<Cfg>::interpolateBatch(
    recording::BatchTable& batch,
    std::size_t side,
    seissol::parallel::runtime::StreamRuntime& runtime) const {
  using SideReal = Real<SideCfg>;
  auto* derivatives = batch.get<SideReal*>(SideBatches::Derivatives);
  auto* tracesOfSide = batch.get<SideReal*>(SideBatches::TraceOfSide);

  // each point in time has its own coefficients
  const auto sides = derivatives->getSize();
  const auto& coefficients = coefficientsOf<SideCfg>();
  Time<SideCfg> timeKernel;
  for (std::size_t point = 0; point < dr::misc::TimeSteps<Cfg>; ++point) {
    timeKernel.evaluateTraceBatched(coefficients.atPoints[point],
                                    const_cast<const SideReal**>(derivatives->getDeviceDataPtr()),
                                    tracesOfSide->getDeviceDataPtr() + point * sides,
                                    sides,
                                    runtime.stream());
  }

  // all points in time at once
  const auto count = tracesOfSide->getSize();
  assert(count == dr::misc::TimeSteps<Cfg> * sides);
  const auto readTraces = [&](real** traces) {
    const auto ofFaces = [&](auto variable) {
      return batch.get<real*>(variable)->getDeviceDataPtr();
    };
    if constexpr (FaultHandsTraction<Cfg>) {
      dynamicRupture::kernel::gpu_faultLoadOfSide<Cfg> atPoints;
      atPoints.bindGlobals(globalData_->onDevice<Cfg>());
      atPoints.faceTraceNeighbor = const_cast<const real**>(traces);
      atPoints.faultLoadMatrix(side) = const_cast<const real**>(ofFaces(SideBatches::LoadMatrix));
      atPoints.faultLoad = ofFaces(SideBatches::Load);
      executeBatched(atPoints, count, runtime.stream(), side);
    } else {
      dynamicRupture::kernel::gpu_evaluateAndRotateTraceAtInterpolationPoints<Cfg> atPoints;
      atPoints.bindGlobals(globalData_->onDevice<Cfg>());
      bindFaultRotation<Cfg>(atPoints,
                             const_cast<const real**>(ofFaces(SideBatches::RotationOfFace)));
      atPoints.faceTraceNeighbor = const_cast<const real**>(traces);
      atPoints.QInterpolated = ofFaces(SideBatches::StateRead);
      executeBatched(atPoints, count, runtime.stream(), side);
    }
  };
  if constexpr (std::is_same_v<Cfg, SideCfg>) {
    readTraces(tracesOfSide->getDeviceDataPtr());
  } else {
    // the conversion keeps the parametrisation of the side
    auto** tracesOfFace = batch.get<real*>(SideBatches::TraceOfFace)->getDeviceDataPtr();
    faultTracesIn<Cfg, SideCfg>(
        *globalData_,
        const_cast<const SideReal**>(tracesOfSide->getDeviceDataPtr()),
        batch.get<CanonicalReal<Cfg>*>(SideBatches::CanonicalOfSide)->getDeviceDataPtr(),
        tracesOfFace,
        count,
        runtime);
    readTraces(tracesOfFace);
  }
}

template <typename Cfg>
template <typename SideCfg>
void FaultConfigBoundary<Cfg>::handTractionBatch(
    recording::BatchTable& batch,
    std::size_t side,
    seissol::parallel::runtime::StreamRuntime& runtime) const {
  using SideReal = Real<SideCfg>;
  using Canonical = CanonicalReal<Cfg>;
  const auto& poolOfSide = globalData_->onDevice<SideCfg>();
  const auto table = [&](auto variable, auto entry) {
    return batch.get<decltype(entry)>(variable)->getDeviceDataPtr();
  };
  const auto tableOfConst = [&](auto variable, auto entry) {
    return const_cast<const std::remove_pointer_t<decltype(entry)>**>(table(variable, entry));
  };
  constexpr real* OfFace = nullptr;
  constexpr SideReal* OfSide = nullptr;
  constexpr Canonical* InCanonical = nullptr;

  auto** tracesOfFace = table(SideBatches::TraceOfFace, OfFace);
  auto** tracesOfSide = table(SideBatches::TraceOfSide, OfSide);
  const auto traceCount = batch.get<real*>(SideBatches::TraceOfFace)->getSize();
  const auto count = traceCount / (MissesPartOf<Cfg, SideCfg> ? 2 : 1);

  // the traces that the sides would read of a neighbor in the configuration of the face
  if constexpr (!FaultHandsTraction<Cfg>) {
    dynamicRupture::kernel::gpu_tractionTraceOfState<Cfg> krnl;
    krnl.bindGlobals(globalData_->onDevice<Cfg>());
    bindFaultRotation<Cfg>(krnl, tableOfConst(SideBatches::RotationOfFace, OfFace));
    krnl.imposedState = tableOfConst(SideBatches::StateOfFace, OfFace);
    krnl.faceTrace = tracesOfFace;
    executeBatched(krnl, count, runtime.stream(), side);
  }

  // those of the sides over the step, integrated as the friction law integrates, and behind the
  // tractions what the faces saw of them
  if constexpr (HandoverTakesOwnTrace<Cfg, SideCfg>) {
    Time<SideCfg> timeKernel;
    timeKernel.evaluateTraceBatched(coefficientsOf<SideCfg>().integral,
                                    tableOfConst(SideBatches::Derivatives, OfSide),
                                    table(SideBatches::OwnTrace, OfSide),
                                    count,
                                    runtime.stream());
  }
  if constexpr (MissesPartOf<Cfg, SideCfg>) {
    faultTracesIn<Cfg, SideCfg>(*globalData_,
                                tableOfConst(SideBatches::OwnTrace, OfSide),
                                table(SideBatches::CanonicalOfSide, InCanonical),
                                tracesOfFace + count,
                                count,
                                runtime);
  }
  faultTracesIn<SideCfg, Cfg>(*globalData_,
                              const_cast<const real**>(tracesOfFace),
                              table(SideBatches::CanonicalOfFace, InCanonical),
                              tracesOfSide,
                              traceCount,
                              runtime);

  if constexpr (HandoverTakesOwnTrace<Cfg, SideCfg>) {
    const auto** own = tableOfConst(SideBatches::OwnTrace, OfSide);
    const auto** seen =
        MissesPartOf<Cfg, SideCfg> ? const_cast<const SideReal**>(tracesOfSide) + count : own;
    const auto** rotations = tableOfConst(SideBatches::RotationOfSide, OfSide);
    if constexpr (FaultHandsTraction<SideCfg>) {
      dynamicRupture::kernel::gpu_outgoingTraction<SideCfg> krnl;
      krnl.bindGlobals(poolOfSide);
      bindFaultRotation<SideCfg>(krnl, rotations);
      krnl.tractionRotation = rotations;
      krnl.extraOffset_tractionRotation = TractionRotationOffset<SideCfg>;
      krnl.faceTrace = own;
      krnl.faceTraceSeen = seen;
      krnl.faultImpedance = tableOfConst(SideBatches::Impedance, OfSide);
      krnl.tractionTrace(side) = tracesOfSide;
      executeBatched(krnl, count, runtime.stream(), side);
    } else {
      dynamicRupture::kernel::gpu_stateOfTractionTrace<SideCfg> krnl;
      krnl.bindGlobals(poolOfSide);
      bindFaultRotation<SideCfg>(krnl, rotations);
      krnl.faceTraceNeighbor = const_cast<const SideReal**>(tracesOfSide);
      krnl.faceTrace = own;
      krnl.faceTraceSeen = seen;
      krnl.faultImpedance = tableOfConst(SideBatches::Impedance, OfSide);
      krnl.faultAdmittance = tableOfConst(SideBatches::Admittance, OfSide);
      krnl.imposedState = table(SideBatches::StateOfSide, OfSide);
      executeBatched(krnl, count, runtime.stream(), side);
    }
  }
}

template <typename Cfg>
template <typename SideCfg>
void FaultConfigBoundary<Cfg>::handStateBatch(
    recording::BatchTable& batch,
    std::size_t side,
    seissol::parallel::runtime::StreamRuntime& runtime) const {
  using SideReal = Real<SideCfg>;
  using Canonical = CanonicalReal<Cfg>;
  constexpr auto Kind = HandoverTo<Cfg, SideCfg>;
  const auto& poolOfFace = globalData_->onDevice<Cfg>();
  const auto& poolOfSide = globalData_->onDevice<SideCfg>();
  const auto table = [&](auto variable, auto entry) {
    return batch.get<decltype(entry)>(variable)->getDeviceDataPtr();
  };
  const auto tableOfConst = [&](auto variable, auto entry) {
    return const_cast<const std::remove_pointer_t<decltype(entry)>**>(table(variable, entry));
  };
  constexpr real* OfFace = nullptr;
  constexpr SideReal* OfSide = nullptr;
  constexpr Canonical* InCanonical = nullptr;

  const auto** imposed = tableOfConst(SideBatches::StateOfFace, OfFace);
  auto** targets = table(SideBatches::StateOfSide, OfSide);
  const auto count = batch.get<real*>(SideBatches::StateOfFace)->getSize();

  if constexpr (Kind == Handover::State) {
    dynamicRupture::kernel::gpu_toFaultState<Cfg> ofFace;
    ofFace.bindGlobals(poolOfFace);
    ofFace.imposedState = imposed;
    ofFace.faultState = table(SideBatches::State, InCanonical);
    executeBatched(ofFace, count, runtime.stream());

    dynamicRupture::kernel::gpu_fromFaultState<SideCfg> ofSide;
    ofSide.bindGlobals(poolOfSide);
    ofSide.faultState = tableOfConst(SideBatches::State, InCanonical);
    ofSide.imposedState = targets;
    executeBatched(ofSide, count, runtime.stream());
  } else {
    // the trace of the side over the step, integrated as the friction law integrates
    const auto** own = tableOfConst(SideBatches::OwnTrace, OfSide);
    Time<SideCfg> timeKernel;
    timeKernel.evaluateTraceBatched(coefficientsOf<SideCfg>().integral,
                                    tableOfConst(SideBatches::Derivatives, OfSide),
                                    table(SideBatches::OwnTrace, OfSide),
                                    count,
                                    runtime.stream());
    const auto** read = tableOfConst(SideBatches::StateRead, OfFace);
    const auto** rotations = tableOfConst(SideBatches::RotationOfSide, OfSide);

    if constexpr (Kind == Handover::Change) {
      dynamicRupture::kernel::gpu_toFaultChange<Cfg> ofFace;
      ofFace.bindGlobals(poolOfFace);
      bindStates<Cfg>(ofFace, imposed, read, timeWeights_);
      ofFace.faultState = table(SideBatches::State, InCanonical);
      executeBatched(ofFace, count, runtime.stream());

      dynamicRupture::kernel::gpu_fromFaultChange<SideCfg> ofSide;
      ofSide.bindGlobals(poolOfSide);
      bindFaultRotation<SideCfg>(ofSide, rotations);
      ofSide.faultState = tableOfConst(SideBatches::State, InCanonical);
      ofSide.faceTrace = own;
      ofSide.imposedState = targets;
      executeBatched(ofSide, count, runtime.stream(), side);
    } else {
      auto** tracesOfFace = table(SideBatches::TraceOfFace, OfFace);
      dynamicRupture::kernel::gpu_toFaultChangeTrace<Cfg> ofFace;
      ofFace.bindGlobals(poolOfFace);
      bindStates<Cfg>(ofFace, imposed, read, timeWeights_);
      bindFaultRotation<Cfg>(ofFace, tableOfConst(SideBatches::RotationOfFace, OfFace));
      ofFace.faceTrace = tracesOfFace;
      executeBatched(ofFace, count, runtime.stream());

      if constexpr (Kind == Handover::ChangeTraceAbsorbing) {
        // what the face saw of the trace of the side, behind the changes
        faultTracesIn<Cfg, SideCfg>(*globalData_,
                                    own,
                                    table(SideBatches::CanonicalOfSide, InCanonical),
                                    tracesOfFace + count,
                                    count,
                                    runtime);
      }
      faultTracesIn<SideCfg, Cfg>(*globalData_,
                                  const_cast<const real**>(tracesOfFace),
                                  table(SideBatches::CanonicalOfFace, InCanonical),
                                  table(SideBatches::TraceOfSide, OfSide),
                                  batch.get<real*>(SideBatches::TraceOfFace)->getSize(),
                                  runtime);
      const auto** changes = tableOfConst(SideBatches::TraceOfSide, OfSide);

      const auto imposeOnSides = [&](auto&& ofSide) {
        ofSide.bindGlobals(poolOfSide);
        bindFaultRotation<SideCfg>(ofSide, rotations);
        ofSide.faceTraceNeighbor = changes;
        ofSide.faceTrace = own;
        ofSide.imposedState = targets;
        executeBatched(ofSide, count, runtime.stream(), side);
      };
      if constexpr (Kind == Handover::ChangeTrace) {
        imposeOnSides(dynamicRupture::kernel::gpu_fromFaultChangeTrace<SideCfg>{});
      } else {
        dynamicRupture::kernel::gpu_fromFaultChangeTraceAbsorbing<SideCfg> ofSide;
        ofSide.faceTraceSeen = changes + count;
        ofSide.faultImpedance = tableOfConst(SideBatches::Impedance, OfSide);
        ofSide.faultAdmittance = tableOfConst(SideBatches::Admittance, OfSide);
        imposeOnSides(ofSide);
      }
    }
  }
}
#endif

namespace {

/// What the conversion of a trace of the configuration `SideCfg` into one of the configuration
/// `Cfg` takes (see faultTraceIn()).
template <typename Cfg, typename SideCfg>
PerformanceEstimate conversionMetrics() {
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

/// What it takes to read a side in the configuration `SideCfg` for a face in the configuration
/// `Cfg`, at all of its points in time.
template <typename Cfg, typename SideCfg>
PerformanceEstimate readingMetrics(std::size_t side) {
  using namespace dynamicRupture::kernel;
  auto estimate = PerformanceEstimate::fromKernel<kernel::faceDerivativesAtTime<SideCfg>>() +
                  conversionMetrics<Cfg, SideCfg>();
  if constexpr (FaultHandsTraction<Cfg>) {
    estimate += PerformanceEstimate::fromKernel<faultLoadOfSide<Cfg>>(side);
  } else {
    estimate +=
        PerformanceEstimate::fromKernel<evaluateAndRotateTraceAtInterpolationPoints<Cfg>>(side);
  }
  return estimate * dr::misc::TimeSteps<Cfg>;
}

/// What it takes to hand a side in the configuration `SideCfg` what a face in the configuration
/// `Cfg` imposes on it.
template <typename Cfg, typename SideCfg>
PerformanceEstimate handoverMetrics() {
  using namespace dynamicRupture::kernel;
  constexpr auto Kind = HandoverTo<Cfg, SideCfg>;
  if constexpr (Kind == Handover::Traction) {
    auto estimate = conversionMetrics<SideCfg, Cfg>();
    if constexpr (!FaultHandsTraction<Cfg>) {
      estimate += PerformanceEstimate::fromKernel<tractionTraceOfState<Cfg>>(0);
    }
    if constexpr (HandoverTakesOwnTrace<Cfg, SideCfg>) {
      estimate += PerformanceEstimate::fromKernel<kernel::faceDerivativesAtTime<SideCfg>>();
      if constexpr (FaultHandsTraction<SideCfg>) {
        estimate += PerformanceEstimate::fromKernel<outgoingTraction<SideCfg>>(0);
      } else {
        estimate += PerformanceEstimate::fromKernel<stateOfTractionTrace<SideCfg>>(0);
      }
    }
    if constexpr (MissesPartOf<Cfg, SideCfg>) {
      estimate += conversionMetrics<Cfg, SideCfg>() + conversionMetrics<SideCfg, Cfg>();
    }
    return estimate;
  } else if constexpr (Kind == Handover::State) {
    return PerformanceEstimate::fromKernel<toFaultState<Cfg>>() +
           PerformanceEstimate::fromKernel<fromFaultState<SideCfg>>();
  } else {
    // the trace of the side over the step
    const auto own = PerformanceEstimate::fromKernel<kernel::faceDerivativesAtTime<SideCfg>>();
    if constexpr (Kind == Handover::Change) {
      return own + PerformanceEstimate::fromKernel<toFaultChange<Cfg>>() +
             PerformanceEstimate::fromKernel<fromFaultChange<SideCfg>>(0);
    } else {
      const auto change = own + PerformanceEstimate::fromKernel<toFaultChangeTrace<Cfg>>() +
                          conversionMetrics<SideCfg, Cfg>();
      if constexpr (Kind == Handover::ChangeTrace) {
        return change + PerformanceEstimate::fromKernel<fromFaultChangeTrace<SideCfg>>(0);
      } else {
        return change + conversionMetrics<Cfg, SideCfg>() + conversionMetrics<SideCfg, Cfg>() +
               PerformanceEstimate::fromKernel<fromFaultChangeTraceAbsorbing<SideCfg>>(0);
      }
    }
  }
}

} // namespace

template <typename Cfg>
PerformanceEstimate FaultConfigBoundary<Cfg>::metrics() const {
  PerformanceEstimate estimate;
  for (const auto face : faces_) {
    for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
      dispatchConfig(faceInformation_[face].sideConfigs[side], [&](auto sideCfg) {
        using SideCfg = decltype(sideCfg);
        if constexpr (ReadsSide<Cfg, SideCfg>) {
          estimate += readingMetrics<Cfg, SideCfg>(side);
        }
        if constexpr (TakesHandover<Cfg, SideCfg>) {
          if (otherSides_[face][side] != initializer::StoragePosition::NullPosition) {
            estimate += handoverMetrics<Cfg, SideCfg>();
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
