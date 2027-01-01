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
#include "Core/Kernels/Operands.h"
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
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <numeric>
#include <tuple>
#include <type_traits>
#include <utils/logger.h>
#include <vector>

#ifdef ACL_DEVICE
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Batch/Table.h"
#endif

namespace seissol::dr {

namespace {

/// How much there is to the Riemann problem of a medium at a fault (see faultConfig()).
constexpr int mediumRank(model::MaterialType type) {
  switch (type) {
  case model::MaterialType::Poroelastic:
    return 4;
  case model::MaterialType::Anisotropic:
    return 3;
  case model::MaterialType::Elastic:
    [[fallthrough]];
  case model::MaterialType::Viscoelastic:
    return 2;
  case model::MaterialType::Damage:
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
  if (Cfg::ConvergenceOrder == SideCfg::ConvergenceOrder) {
    // at the same points; and also in the same form?
    return FaultSubtractsOwnTrace<Cfg> == FaultSubtractsOwnTrace<SideCfg> &&
                   !TakesBackgroundOff<Cfg, SideCfg>
               ? Handover::State
               : Handover::Change;
  }
  return Cfg::ConvergenceOrder < SideCfg::ConvergenceOrder ? Handover::ChangeTraceAbsorbing
                                                           : Handover::ChangeTrace;
}();

/// Whether a face in the configuration `Cfg` can have a side in the configuration `SideCfg`.
template <typename Cfg, typename SideCfg>
constexpr bool ReadsSide = dr::FaultConvertible<Cfg, SideCfg> && dr::ComputesIn<Cfg, SideCfg>;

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

/// The state that the cell of the side of a face at `position` in FaultSides takes from the face:
/// that of a side in another configuration whose cell is on this rank.
bool takesState(const FaultSides::Storage& sides, const initializer::StoragePosition& position) {
  return position != initializer::StoragePosition::NullPosition &&
         sides.lookup<FaultSides::SideInformation>(position).onThisRank;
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
    configboundary::alignScratch(tensor::faultState<Cfg>::size() * sizeof(CanonicalReal<Cfg>));

/// The bytes of scratch memory on the device of a side in the configuration `SideCfg` of a face in
/// the configuration `Cfg`: for what the face reads of it at every point in time, and then, in the
/// same memory, for what the face hands it.
template <typename Cfg, typename SideCfg>
constexpr std::size_t SideBytes = std::max(
    dr::misc::TimeSteps<Cfg> * (TraceBytes<SideCfg> + CanonicalBytes<SideCfg> + TraceBytes<Cfg>),
    3 * TraceBytes<SideCfg> + CanonicalBytes<SideCfg> + 2 * TraceBytes<Cfg> +
        2 * CanonicalBytes<Cfg> + StateBytes<Cfg>);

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
  //! the states that the friction law reads of the side
  struct StateReadTag {};
  static constexpr recording::BatchVariable<StateReadTag> StateRead{};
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
  //! FaultSides::RestTrace of the side, where the face takes its background off
  struct RestTraceTag {};
  static constexpr recording::BatchVariable<RestTraceTag> RestTrace{};
};

/// The constants of the kernels of the configuration `Cfg` on the host.
template <typename Cfg>
const auto& hostPool() {
  static const auto Pool = seissol::Pool<Cfg>::host();
  return Pool;
}

/// Hands the kernel `krnl` of a face in the configuration `Cfg` what the friction law imposed on a
/// side, `imposed`, and what it read of it at its points in time, `read` (QInterpolatedTimeArray),
/// with their weights `weights`: pointers, or a table of them for a batch; the rest of its operands
/// from `sources` (see bindOperands).
template <typename Cfg, typename KernelT, typename PtrT, typename... SourceT>
void bindStates(KernelT& krnl,
                PtrT imposed,
                PtrT read,
                const std::vector<double>& weights,
                const SourceT&... sources) {
  static_assert(tensor::QDR<Cfg>::size(0) == tensor::QInterpolated<Cfg>::size());
  bindOperands<Cfg>(krnl,
                    operand<tensor::imposedState>(imposed),
                    operand<tensor::QDR>(read),
                    operand<tensor::faultWeight>([&](std::size_t point) { return weights[point]; }),
                    sources...);
}

/// Adds the trace `rest` that the cell of a side in the configuration `SideCfg` writes per unit of
/// time as long as nothing moves to its trace `trace`, with the weight `weight`: a negative one
/// takes the background off a trace over a time of that length.
template <typename SideCfg>
void addRestTrace(const Real<SideCfg>* rest, double weight, Real<SideCfg>* trace) {
  assert(rest != nullptr);
  dynamicRupture::kernel::addRestTrace<SideCfg> krnl;
  krnl.bindGlobals(hostPool<SideCfg>());
  bindOperands<SideCfg>(krnl,
                        operand<tensor::restTrace>(rest),
                        operand<tensor::restWeight>(weight),
                        operand<tensor::faceTrace>(trace));
  krnl.execute();
}

/// Writes the trace `ofSide` at one time of a side in the configuration `SideCfg`, to which `data`
/// belongs, as a face of a fault of the configuration `Cfg` reads it, to `trace`.
template <typename Cfg, typename SideCfg>
void readTrace(Real<SideCfg>* ofSide, const FaultSideData& data, Real<Cfg>* trace) {
  if constexpr (TakesBackgroundOff<Cfg, SideCfg>) {
    addRestTrace<SideCfg>(static_cast<const Real<SideCfg>*>(data.restTrace), -1, ofSide);
  }
  const auto* converted = faultTraceIn<Cfg, SideCfg>(ofSide, trace);
  if (converted != trace) {
    std::copy_n(converted, SolverOf<Cfg>::FaceTraceSize, trace);
  }
}

/// FaultSides::RestTrace of the cell at `position`, on the device.
template <typename SideCfg>
Real<SideCfg>* restTraceOnDevice(FaultSides::Storage& sides,
                                 const initializer::StoragePosition& position) {
  static_assert(TransportsMoreThanState<SideCfg>);
  return sides.layer(position.color)
      .template var<FaultSides::RestTrace>(SideCfg(),
                                           initializer::AllocationPlace::Device)[position.cell];
}

#ifdef ACL_DEVICE
/// addRestTrace() for the `count` traces `traces` of a batch on the device.
template <typename SideCfg>
void addRestTraces(GlobalDataStore& globalData,
                   const Real<SideCfg>** rest,
                   double weight,
                   Real<SideCfg>** traces,
                   std::size_t count,
                   seissol::parallel::runtime::StreamRuntime& runtime) {
  dynamicRupture::kernel::gpu_addRestTrace<SideCfg> krnl;
  krnl.bindGlobals(globalData.onDevice<SideCfg>());
  bindOperands<SideCfg>(krnl,
                        operand<tensor::restTrace>(rest),
                        operand<tensor::restWeight>(weight),
                        operand<tensor::faceTrace>(traces));
  executeBatched(krnl, count, runtime);
}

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
  toCanonicalTraces<SideCfg>(globalData.onDevice<SideCfg>(), traces, canonical, count, runtime);
  const auto** toRead = const_cast<const CanonicalReal<SideCfg>**>(canonical);
  if constexpr (FamilyConvertible<Cfg, SideCfg>) {
    fromCanonicalTraces<Cfg>(globalData.onDevice<Cfg>(), toRead, converted, count, runtime);
  } else {
    constexpr auto Family = FamilyOf<SideCfg>;
    kernel::gpu_fromFaultCanonical<Cfg> krnl;
    krnl.bindGlobals(globalData.onDevice<Cfg>());
    bindOperands<Cfg>(krnl,
                      // (the kernel of a family reads the member of that one alone)
                      operand<tensor::coupledCanonicalTrace>([&](std::size_t) { return toRead; }),
                      operand<tensor::faceTraceNeighbor>(converted));
    executeBatched(krnl, count, runtime, Family);
  }
}
#endif

} // namespace

template <typename Cfg>
FaultSideData faultSideData(const seissol::DynamicRupture::Layer& faces,
                            const FaultSides::Storage& sides,
                            std::size_t face,
                            std::size_t side) {
  using Faces = seissol::DynamicRupture;
  const auto config = faces.var<Faces::FaceInformation>()[face].sideConfigs[side];
  if (config == configIdOf<Cfg>()) {
    return {.localData = side == 0 ? &faces.var<Faces::SideLocalDataPlus>(Cfg())[face]
                                   : &faces.var<Faces::SideLocalDataMinus>(Cfg())[face]};
  }
  const auto& position = faces.var<Faces::OtherSides>()[face][side];
  if (position == initializer::StoragePosition::NullPosition) {
    // a ghost cell of whose material the face needs nothing
    return {};
  }
  return dispatchConfig(config, [&](auto sideCfg) {
    return FaultSideData{.localData = &sides.lookup<FaultSides::LocalData>(sideCfg, position),
                         .restTrace = &sides.lookup<FaultSides::RestTrace>(sideCfg, position)};
  });
}

template <typename Cfg>
void transportedOfDofs(const void* dofs,
                       [[maybe_unused]] const FaultSideData& data,
                       Real<Cfg>* transported) {
  // the degrees of freedom of a cell on another rank need not be aligned
  if constexpr (TransportsMoreThanState<Cfg>) {
    assert(data.localData != nullptr);
    alignas(Alignment) Real<Cfg> state[tensor::Q<Cfg>::size()];
    std::memcpy(state, dofs, sizeof(state));
    Time<Cfg>::stateToTransport(
        state, *static_cast<const SolverOf<Cfg>::LocalData*>(data.localData), transported);
  } else {
    static_assert(tensor::Q<Cfg>::size() == tensor::I<Cfg>::size());
    std::memcpy(transported, dofs, tensor::Q<Cfg>::size() * sizeof(Real<Cfg>));
  }
}

template <typename Cfg>
void faultTraceOfDofs(ConfigId config,
                      std::size_t cellSide,
                      const void* dofs,
                      const FaultSideData& data,
                      Real<Cfg>* trace) {
  dispatchConfig(config, [&](auto sideCfg) {
    using SideCfg = decltype(sideCfg);
    if constexpr (FaultTraceConvertible<Cfg, SideCfg>) {
      using SideReal = Real<SideCfg>;
      alignas(Alignment) SideReal ofCell[tensor::I<SideCfg>::size()];
      transportedOfDofs<SideCfg>(dofs, data, ofCell);

      alignas(Alignment) SideReal ofSide[SolverOf<SideCfg>::FaceTraceSize];
      kernel::faceTrace<SideCfg> krnl;
      krnl.bindGlobals(hostPool<SideCfg>());
      bindOperands<SideCfg>(krnl, operand<tensor::I>(ofCell), operand<tensor::faceTrace>(ofSide));
      krnl.execute(cellSide);

      readTrace<Cfg, SideCfg>(ofSide, data, trace);
    } else {
      failWithoutConversion(config, configIdOf<Cfg>());
    }
  });
}

template <typename Cfg>
void faultTraceAtTime(ConfigId config,
                      double time,
                      double timestep,
                      const void* faceDerivatives,
                      const FaultSideData& data,
                      Real<Cfg>* trace) {
  dispatchConfig(config, [&](auto sideCfg) {
    using SideCfg = decltype(sideCfg);
    if constexpr (FaultTraceConvertible<Cfg, SideCfg>) {
      using SideReal = Real<SideCfg>;
      alignas(Alignment) SideReal ofSide[SolverOf<SideCfg>::FaceTraceSize];
      Time<SideCfg> timeKernel;
      timeKernel.evaluateTrace(timeBasis<SideCfg>().point(time, timestep),
                               static_cast<const SideReal*>(faceDerivatives),
                               ofSide);
      readTrace<Cfg, SideCfg>(ofSide, data, trace);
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
  duration_ = std::accumulate(timeWeights.begin(), timeWeights.end(), 0.0);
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
  dynamicRupture::kernel::evaluateAndRotateTraceAtInterpolationPoints<Cfg> atPoints;
  atPoints.bindGlobals(hostPool<Cfg>());
  for (std::size_t point = 0; point < dr::misc::TimeSteps<Cfg>; ++point) {
    timeKernel.evaluateTrace(coefficients.atPoints[point], derivatives, ofSide);
    if constexpr (TakesBackgroundOff<Cfg, SideCfg>) {
      const auto& position = otherSides_[face][side];
      addRestTrace<SideCfg>(sides_->layer(position.color)
                                .template var<FaultSides::RestTrace>(SideCfg())[position.cell],
                            -1,
                            ofSide);
    }
    // the conversion keeps the parametrisation of the side
    bindOperands<Cfg>(
        atPoints,
        heldBy(godunovData_[face]),
        operand<tensor::faceTraceNeighbor>(faultTraceIn<Cfg, SideCfg>(ofSide, buffer)),
        operand<tensor::QInterpolated>(qInterpolated_[side][face][point]));
    atPoints.execute(side);
  }
}

template <typename Cfg>
void FaultConfigBoundary<Cfg>::interpolate(std::size_t face) const {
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
void FaultConfigBoundary<Cfg>::imposeSide(std::size_t face, std::size_t side) const {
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
      bindOperands<Cfg>(
          ofFace, operand<tensor::imposedState>(imposed), operand<tensor::faultState>(state));
      ofFace.execute();

      dynamicRupture::kernel::fromFaultState<SideCfg> ofSide;
      ofSide.bindGlobals(hostPool<SideCfg>());
      bindOperands<SideCfg>(
          ofSide, operand<tensor::faultState>(state), operand<tensor::imposedState>(target));
      ofSide.execute();
    } else {
      dynamicRupture::kernel::toFaultChange<Cfg> ofFace;
      ofFace.bindGlobals(hostPool<Cfg>());
      bindStates<Cfg>(ofFace, imposed, read, timeWeights_, operand<tensor::faultState>(state));
      ofFace.execute();

      dynamicRupture::kernel::fromFaultChange<SideCfg> ofSide;
      ofSide.bindGlobals(hostPool<SideCfg>());
      bindOperands<SideCfg>(ofSide,
                            operand<tensor::TinvT, tensor::TinvTPoints>(sideRotation),
                            operand<tensor::faultState>(state),
                            operand<tensor::faceTrace>(own),
                            operand<tensor::imposedState>(target));
      ofSide.execute(side);
    }
  } else {
    alignas(Alignment) real trace[SolverOf<Cfg>::FaceTraceSize];
    dynamicRupture::kernel::toFaultChangeTrace<Cfg> ofFace;
    ofFace.bindGlobals(hostPool<Cfg>());
    bindStates<Cfg>(ofFace,
                    imposed,
                    read,
                    timeWeights_,
                    heldBy(godunovData_[face]),
                    operand<tensor::faceTrace>(trace));
    ofFace.execute();

    alignas(Alignment) SideReal buffer[SolverOf<SideCfg>::FaceTraceSize];
    const auto* change = faultTraceIn<SideCfg, Cfg>(trace, buffer);
    const auto imposeOnSide = [&](auto ofSide, const auto&... sources) {
      ofSide.bindGlobals(hostPool<SideCfg>());
      bindOperands<SideCfg>(ofSide,
                            operand<tensor::TinvT, tensor::TinvTPoints>(sideRotation),
                            operand<tensor::faceTraceNeighbor>(change),
                            operand<tensor::faceTrace>(own),
                            operand<tensor::imposedState>(target),
                            sources...);
      ofSide.execute(side);
    };
    if constexpr (Kind == Handover::ChangeTrace) {
      imposeOnSide(dynamicRupture::kernel::fromFaultChangeTrace<SideCfg>{});
    } else {
      // what the face saw of the trace of the side; the background, which it does not know, is no
      // wave that leaves the cell
      alignas(Alignment) real ownInFace[SolverOf<Cfg>::FaceTraceSize];
      alignas(Alignment) SideReal seen[SolverOf<SideCfg>::FaceTraceSize];
      if constexpr (TakesBackgroundOff<Cfg, SideCfg>) {
        const auto* rest = layer.template var<FaultSides::RestTrace>(SideCfg())[position.cell];
        std::copy_n(own, SolverOf<SideCfg>::FaceTraceSize, seen);
        addRestTrace<SideCfg>(rest, -duration_, seen);
        faultTraceIn<SideCfg, Cfg>(faultTraceIn<Cfg, SideCfg>(seen, ownInFace), seen);
        addRestTrace<SideCfg>(rest, duration_, seen);
      } else {
        faultTraceIn<SideCfg, Cfg>(faultTraceIn<Cfg, SideCfg>(own, ownInFace), seen);
      }
      const auto& absorption = layer.template var<FaultSides::Absorption>(SideCfg())[position.cell];
      imposeOnSide(dynamicRupture::kernel::fromFaultChangeTraceAbsorbing<SideCfg>{},
                   operand<tensor::faceTraceSeen>(seen),
                   operand<tensor::faultImpedance>(absorption.impedance),
                   operand<tensor::faultAdmittance>(absorption.admittance));
    }
  }
}

template <typename Cfg>
void FaultConfigBoundary<Cfg>::impose(std::size_t face) const {
  for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
    if (!takesState(*sides_, otherSides_[face][side])) {
      continue;
    }
    const auto config = faceInformation_[face].sideConfigs[side];
    dispatchConfig(config, [&](auto sideCfg) {
      using SideCfg = decltype(sideCfg);
      if constexpr (TakesHandover<Cfg, SideCfg>) {
        imposeSide<SideCfg>(face, side);
      } else {
        failWithoutConversion(configIdOf<Cfg>(), config);
      }
    });
  }
}

template <typename Cfg>
std::size_t FaultConfigBoundary<Cfg>::scratchBytes(seissol::DynamicRupture::Layer& faces) {
  const auto* faceInformation = faces.var<seissol::DynamicRupture::FaceInformation>();
  std::size_t bytes = 0;
  for (std::size_t face = 0; face < faces.size(); ++face) {
    for (const auto config : faceInformation[face].sideConfigs) {
      bytes += dispatchConfig(config, [](auto sideCfg) -> std::size_t {
        using SideCfg = decltype(sideCfg);
        if constexpr (TakesHandoverOnDevice<Cfg, SideCfg>) {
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
      if constexpr (TakesHandoverOnDevice<Cfg, SideCfg>) {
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
  constexpr auto Kind = HandoverTo<Cfg, SideCfg>;
  constexpr auto TimeSteps = dr::misc::TimeSteps<Cfg>;

  const auto* faceInformation = faces.var<seissol::DynamicRupture::FaceInformation>();
  const auto* otherSides = faces.var<seissol::DynamicRupture::OtherSides>();
  std::vector<std::size_t> facesOfBatch;
  for (std::size_t face = 0; face < faces.size(); ++face) {
    if (faceInformation[face].sideConfigs[side] == configIdOf<SideCfg>()) {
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
  auto* statesRead =
      side == 0
          ? faces.var<seissol::DynamicRupture::QInterpolatedPlus>(Cfg(), AllocationPlace::Device)
          : faces.var<seissol::DynamicRupture::QInterpolatedMinus>(Cfg(), AllocationPlace::Device);
  auto* statesImposed =
      side == 0
          ? faces.var<seissol::DynamicRupture::ImposedStatePlus>(Cfg(), AllocationPlace::Device)
          : faces.var<seissol::DynamicRupture::ImposedStateMinus>(Cfg(), AllocationPlace::Device);

  {
    const auto count = facesOfBatch.size();
    std::vector<SideReal*> derivatives(count);
    std::vector<SideReal*> tracesOfSide(TimeSteps * count);
    std::vector<Canonical*> canonicalOfSide(TimeSteps * count);
    std::vector<real*> tracesOfFace(TimeSteps * count);
    std::vector<real*> states(TimeSteps * count);
    std::vector<real*> rotations(TimeSteps * count);
    // (written for a damaged side only)
    // NOLINTNEXTLINE(misc-const-correctness)
    std::vector<SideReal*> restTraces;
    for (std::size_t i = 0; i < count; ++i) {
      const auto face = facesOfBatch[i];
      SideScratch ofSide(scratch + i * SideBytes<Cfg, SideCfg>);
      derivatives[i] = static_cast<SideReal*>(derivativesOfFaces[face]);
      for (std::size_t point = 0; point < TimeSteps; ++point) {
        const auto element = point * count + i;
        tracesOfSide[element] = ofSide.take<SideReal>(TraceBytes<SideCfg>);
        canonicalOfSide[element] = ofSide.take<Canonical>(CanonicalBytes<SideCfg>);
        tracesOfFace[element] = ofSide.take<real>(TraceBytes<Cfg>);
        states[element] = statesRead[face][point];
        rotations[element] = godunovData[face].dataTinvT;
      }
    }
    if constexpr (TakesBackgroundOff<Cfg, SideCfg>) {
      restTraces.reserve(TimeSteps * count);
      for (std::size_t point = 0; point < TimeSteps; ++point) {
        for (const auto face : facesOfBatch) {
          restTraces.push_back(restTraceOnDevice<SideCfg>(sides, otherSides[face][side]));
        }
      }
    }
    auto& batch = faces.getConditionalTable()[SideBatches::key(
        SideBatches::Read, configIdOf<SideCfg>(), side)];
    batch.set(SideBatches::Derivatives, derivatives);
    batch.set(SideBatches::TraceOfSide, tracesOfSide);
    batch.set(SideBatches::CanonicalOfSide, canonicalOfSide);
    batch.set(SideBatches::TraceOfFace, tracesOfFace);
    batch.set(SideBatches::StateRead, states);
    batch.set(SideBatches::RotationOfFace, rotations);
    if constexpr (TakesBackgroundOff<Cfg, SideCfg>) {
      batch.set(SideBatches::RestTrace, restTraces);
    }
  }

  // The cell of a side on another rank gets its state from the face there. Two traces go from the
  // face to a side that absorbs, the second one behind the first ones of all sides: the change, and
  // what the face sees of the own trace of the side.
  std::vector<std::size_t> imposing;
  for (std::size_t i = 0; i < facesOfBatch.size(); ++i) {
    if (takesState(sides, otherSides[facesOfBatch[i]][side])) {
      imposing.push_back(i);
    }
  }
  if (!imposing.empty()) {
    const auto count = imposing.size();
    constexpr std::size_t TraceCount = Kind == Handover::ChangeTraceAbsorbing ? 2 : 1;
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
    // (written for a damaged side only)
    // NOLINTNEXTLINE(misc-const-correctness)
    std::vector<SideReal*> restTraces(count);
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
      read[i] = statesRead[face][0];
      imposed[i] = statesImposed[face];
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
      if constexpr (TakesBackgroundOff<Cfg, SideCfg>) {
        restTraces[i] = restTraceOnDevice<SideCfg>(sides, position);
      }
    }

    auto& batch = faces.getConditionalTable()[SideBatches::key(
        SideBatches::Impose, configIdOf<SideCfg>(), side)];
    batch.set(SideBatches::StateOfFace, imposed);
    batch.set(SideBatches::StateOfSide, targets);
    if constexpr (Kind == Handover::State || Kind == Handover::Change) {
      batch.set(SideBatches::State, states);
    }
    if constexpr (Kind != Handover::State) {
      batch.set(SideBatches::StateRead, read);
      batch.set(SideBatches::Derivatives, derivatives);
      batch.set(SideBatches::OwnTrace, own);
      batch.set(SideBatches::RotationOfSide, rotationsOfSide);
    }
    if constexpr (Kind == Handover::ChangeTrace || Kind == Handover::ChangeTraceAbsorbing) {
      batch.set(SideBatches::RotationOfFace, rotationsOfFace);
      batch.set(SideBatches::TraceOfFace, tracesOfFace);
      batch.set(SideBatches::CanonicalOfFace, canonicalOfFace);
      batch.set(SideBatches::TraceOfSide, tracesOfSide);
    }
    if constexpr (Kind == Handover::ChangeTraceAbsorbing) {
      batch.set(SideBatches::CanonicalOfSide, canonicalOfSide);
      batch.set(SideBatches::Impedance, impedances);
      batch.set(SideBatches::Admittance, admittances);
      if constexpr (TakesBackgroundOff<Cfg, SideCfg>) {
        batch.set(SideBatches::RestTrace, restTraces);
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
    imposeBatch<decltype(sideCfg)>(batch, side, runtime);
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
  for (const auto& entry : coefficients_) {
    const auto config = entry.first;
    for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
      const auto batch = table.find(SideBatches::key(kernel, config, side));
      if (batch == table.end()) {
        continue;
      }
      dispatchConfig(config, [&](auto sideCfg) {
        if constexpr (TakesHandoverOnDevice<Cfg, decltype(sideCfg)>) {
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
  auto* canonical = batch.get<CanonicalReal<Cfg>*>(SideBatches::CanonicalOfSide);
  auto* tracesOfFace = batch.get<real*>(SideBatches::TraceOfFace);

  // each point in time has its own coefficients
  const auto sides = derivatives->getSize();
  const auto& coefficients = coefficientsOf<SideCfg>();
  Time<SideCfg> timeKernel;
  for (std::size_t point = 0; point < dr::misc::TimeSteps<Cfg>; ++point) {
    timeKernel.evaluateTraceBatched(coefficients.atPoints[point],
                                    const_cast<const SideReal**>(derivatives->getDeviceDataPtr()),
                                    tracesOfSide->getDeviceDataPtr() + point * sides,
                                    sides,
                                    runtime);
  }

  // all points in time at once
  const auto count = tracesOfSide->getSize();
  assert(count == dr::misc::TimeSteps<Cfg> * sides);
  if constexpr (TakesBackgroundOff<Cfg, SideCfg>) {
    auto* restTraces = batch.get<SideReal*>(SideBatches::RestTrace);
    addRestTraces<SideCfg>(*globalData_,
                           const_cast<const SideReal**>(restTraces->getDeviceDataPtr()),
                           -1,
                           tracesOfSide->getDeviceDataPtr(),
                           count,
                           runtime);
  }
  faultTracesIn<Cfg, SideCfg>(*globalData_,
                              const_cast<const SideReal**>(tracesOfSide->getDeviceDataPtr()),
                              canonical->getDeviceDataPtr(),
                              tracesOfFace->getDeviceDataPtr(),
                              count,
                              runtime);

  dynamicRupture::kernel::gpu_evaluateAndRotateTraceAtInterpolationPoints<Cfg> atPoints;
  atPoints.bindGlobals(globalData_->onDevice<Cfg>());
  // (the conversion keeps the parametrisation of the side)
  bindOperandsBatched<Cfg>(atPoints,
                           batch,
                           operand<tensor::TinvT, tensor::TinvTPoints>(SideBatches::RotationOfFace),
                           operand<tensor::faceTraceNeighbor>(SideBatches::TraceOfFace),
                           operand<tensor::QInterpolated>(SideBatches::StateRead));
  runBatched<Cfg>(atPoints, runtime, side);
}

template <typename Cfg>
template <typename SideCfg>
void FaultConfigBoundary<Cfg>::imposeBatch(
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
    bindOperands<Cfg>(ofFace,
                      operand<tensor::imposedState>(imposed),
                      operand<tensor::faultState>(table(SideBatches::State, InCanonical)));
    executeBatched(ofFace, count, runtime);

    dynamicRupture::kernel::gpu_fromFaultState<SideCfg> ofSide;
    ofSide.bindGlobals(poolOfSide);
    bindOperands<SideCfg>(
        ofSide,
        operand<tensor::faultState>(tableOfConst(SideBatches::State, InCanonical)),
        operand<tensor::imposedState>(targets));
    executeBatched(ofSide, count, runtime);
  } else {
    // the trace of the side over the step, integrated as the friction law integrates
    const auto** own = tableOfConst(SideBatches::OwnTrace, OfSide);
    Time<SideCfg> timeKernel;
    timeKernel.evaluateTraceBatched(coefficientsOf<SideCfg>().integral,
                                    tableOfConst(SideBatches::Derivatives, OfSide),
                                    table(SideBatches::OwnTrace, OfSide),
                                    count,
                                    runtime);
    const auto** read = tableOfConst(SideBatches::StateRead, OfFace);
    const auto** rotations = tableOfConst(SideBatches::RotationOfSide, OfSide);

    if constexpr (Kind == Handover::Change) {
      dynamicRupture::kernel::gpu_toFaultChange<Cfg> ofFace;
      ofFace.bindGlobals(poolOfFace);
      bindStates<Cfg>(ofFace,
                      imposed,
                      read,
                      timeWeights_,
                      operand<tensor::faultState>(table(SideBatches::State, InCanonical)));
      executeBatched(ofFace, count, runtime);

      dynamicRupture::kernel::gpu_fromFaultChange<SideCfg> ofSide;
      ofSide.bindGlobals(poolOfSide);
      bindOperands<SideCfg>(
          ofSide,
          operand<tensor::TinvT, tensor::TinvTPoints>(rotations),
          operand<tensor::faultState>(tableOfConst(SideBatches::State, InCanonical)),
          operand<tensor::faceTrace>(own),
          operand<tensor::imposedState>(targets));
      executeBatched(ofSide, count, runtime, side);
    } else {
      auto** tracesOfFace = table(SideBatches::TraceOfFace, OfFace);
      dynamicRupture::kernel::gpu_toFaultChangeTrace<Cfg> ofFace;
      ofFace.bindGlobals(poolOfFace);
      bindStates<Cfg>(ofFace,
                      imposed,
                      read,
                      timeWeights_,
                      operand<tensor::TinvT, tensor::TinvTPoints>(
                          tableOfConst(SideBatches::RotationOfFace, OfFace)),
                      operand<tensor::faceTrace>(tracesOfFace));
      executeBatched(ofFace, count, runtime);

      // What the face saw of the trace of the side, behind the changes. The background, which it
      // does not know, is no wave that leaves the cell.
      [[maybe_unused]] const auto traceSeen = [&] {
        return table(SideBatches::TraceOfSide, OfSide) + count;
      };
      if constexpr (Kind == Handover::ChangeTraceAbsorbing) {
        const auto** toRead = own;
        if constexpr (TakesBackgroundOff<Cfg, SideCfg>) {
          auto** seen = traceSeen();
          timeKernel.evaluateTraceBatched(coefficientsOf<SideCfg>().integral,
                                          tableOfConst(SideBatches::Derivatives, OfSide),
                                          seen,
                                          count,
                                          runtime);
          addRestTraces<SideCfg>(*globalData_,
                                 tableOfConst(SideBatches::RestTrace, OfSide),
                                 -duration_,
                                 seen,
                                 count,
                                 runtime);
          toRead = const_cast<const SideReal**>(seen);
        }
        faultTracesIn<Cfg, SideCfg>(*globalData_,
                                    toRead,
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
      if constexpr (Kind == Handover::ChangeTraceAbsorbing && TakesBackgroundOff<Cfg, SideCfg>) {
        addRestTraces<SideCfg>(*globalData_,
                               tableOfConst(SideBatches::RestTrace, OfSide),
                               duration_,
                               traceSeen(),
                               count,
                               runtime);
      }
      const auto** changes = tableOfConst(SideBatches::TraceOfSide, OfSide);

      const auto imposeOnSides = [&](auto ofSide, const auto&... sources) {
        ofSide.bindGlobals(poolOfSide);
        bindOperands<SideCfg>(ofSide,
                              operand<tensor::TinvT, tensor::TinvTPoints>(rotations),
                              operand<tensor::faceTraceNeighbor>(changes),
                              operand<tensor::faceTrace>(own),
                              operand<tensor::imposedState>(targets),
                              sources...);
        executeBatched(ofSide, count, runtime, side);
      };
      if constexpr (Kind == Handover::ChangeTrace) {
        imposeOnSides(dynamicRupture::kernel::gpu_fromFaultChangeTrace<SideCfg>{});
      } else {
        imposeOnSides(
            dynamicRupture::kernel::gpu_fromFaultChangeTraceAbsorbing<SideCfg>{},
            operand<tensor::faceTraceSeen>(changes + count),
            operand<tensor::faultImpedance>(tableOfConst(SideBatches::Impedance, OfSide)),
            operand<tensor::faultAdmittance>(tableOfConst(SideBatches::Admittance, OfSide)));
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

/// What it takes to add or to take off the background of a trace of a side in the configuration
/// `SideCfg`, where a face in the configuration `Cfg` does so (see TakesBackgroundOff).
template <typename Cfg, typename SideCfg>
PerformanceEstimate backgroundMetrics() {
  if constexpr (TakesBackgroundOff<Cfg, SideCfg>) {
    return PerformanceEstimate::fromKernel<dynamicRupture::kernel::addRestTrace<SideCfg>>();
  } else {
    return {};
  }
}

/// What it takes to hand a side in the configuration `SideCfg` the state that a face in the
/// configuration `Cfg` imposes on it.
template <typename Cfg, typename SideCfg>
PerformanceEstimate handoverMetrics() {
  using namespace dynamicRupture::kernel;
  constexpr auto Kind = HandoverTo<Cfg, SideCfg>;
  if constexpr (Kind == Handover::State) {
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
               backgroundMetrics<Cfg, SideCfg>() * 2 +
               PerformanceEstimate::fromKernel<fromFaultChangeTraceAbsorbing<SideCfg>>(0);
      }
    }
  }
}

} // namespace

template <typename Cfg>
PerformanceEstimate FaultConfigBoundary<Cfg>::metrics() const {
  using AtPoints = dynamicRupture::kernel::evaluateAndRotateTraceAtInterpolationPoints<Cfg>;
  PerformanceEstimate estimate;
  for (const auto face : faces_) {
    for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
      dispatchConfig(faceInformation_[face].sideConfigs[side], [&](auto sideCfg) {
        using SideCfg = decltype(sideCfg);
        if constexpr (ReadsSide<Cfg, SideCfg>) {
          // every point in time
          estimate += (PerformanceEstimate::fromKernel<kernel::faceDerivativesAtTime<SideCfg>>() +
                       backgroundMetrics<Cfg, SideCfg>() + conversionMetrics<Cfg, SideCfg>() +
                       PerformanceEstimate::fromKernel<AtPoints>(0)) *
                      dr::misc::TimeSteps<Cfg>;
        }
        if constexpr (TakesHandover<Cfg, SideCfg>) {
          if (takesState(*sides_, otherSides_[face][side])) {
            estimate += handoverMetrics<Cfg, SideCfg>();
          }
        }
      });
    }
  }
  return estimate;
}

#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template FaultSideData faultSideData<Cfg>(const seissol::DynamicRupture::Layer&,                 \
                                            const FaultSides::Storage&,                            \
                                            std::size_t,                                           \
                                            std::size_t);                                          \
  template void transportedOfDofs<Cfg>(const void*, const FaultSideData&, Real<Cfg>*);             \
  template void faultTraceOfDofs<Cfg>(                                                             \
      ConfigId, std::size_t, const void*, const FaultSideData&, Real<Cfg>*);                       \
  template void faultTraceAtTime<Cfg>(                                                             \
      ConfigId, double, double, const void*, const FaultSideData&, Real<Cfg>*);                    \
  template class FaultConfigBoundary<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels
