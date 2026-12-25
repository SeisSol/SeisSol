// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FAULTCONFIGBOUNDARY_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FAULTCONFIGBOUNDARY_H_

#include "Alignment.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Batch/ConditionalTable.h"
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
#include "WavePropagation/Physics/FaceCoupling.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/TraceConversion.h"

#include <any>
#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <type_traits>
#include <vector>

namespace seissol::dr {

/**
 * The configuration that a face of a fault between cells of the configurations `plus` and `minus`
 * computes in: one of the two, the same whichever side is the plus side. It is that of the medium
 * whose Riemann problem has the most to it, all of which the friction law needs: a poroelastic
 * solid before an anisotropic one, that before an isotropic one, and a damaged solid last. The
 * impedances of a face between two damaged solids follow the strain of both (dr::NodalImpedance),
 * which the other media do not have; next to those, a damaged solid takes the ones of its undamaged
 * moduli. Among equals, the higher order decides, then the double precision, and then the higher
 * variant (see OperatorVariant).
 */
ConfigId faultConfig(ConfigId plus, ConfigId minus);

} // namespace seissol::dr

namespace seissol::kernels {

/// Whether the configurations `Cfg` and `SideCfg` write the traces on a face, and those of the time
/// derivatives there, alike: one configuration, or variants of one (see OperatorVariant).
template <typename Cfg, typename SideCfg>
constexpr bool SameFaultTraces =
    std::is_same_v<model::MaterialOf<Cfg>, model::MaterialOf<SideCfg>> &&
    std::is_same_v<Real<Cfg>, Real<SideCfg>> &&
    Cfg::ConvergenceOrder == SideCfg::ConvergenceOrder &&
    Cfg::NumSimulations == SideCfg::NumSimulations &&
    SolverOf<Cfg>::FaceTraceSize == SolverOf<SideCfg>::FaceTraceSize &&
    SolverOf<Cfg>::FaceDerivativesSize == SolverOf<SideCfg>::FaceDerivativesSize;

/**
 * Whether a trace that a cell of the configuration `SideCfg` writes on a face of a fault can be
 * read in the configuration `Cfg` (see faultTraceIn()): as it is, or converted through the
 * canonical form of its family as at any other face (see FamilyConvertible). Next to a medium of
 * another family that can lie at a fault, it is the solid of the two that the trace describes: the
 * fluid of a poroelastic one has neither a pressure nor a flux in it.
 */
template <typename Cfg, typename SideCfg>
constexpr bool FaultTraceConvertible =
    SameFaultTraces<Cfg, SideCfg> || FamilyConvertible<Cfg, SideCfg> ||
    (FamilyOf<Cfg> != FamilyOf<SideCfg> &&
     generated::ConfigBoundaryKernels<Cfg>::FaultHost[FamilyOf<SideCfg>] &&
     generated::ConfigBoundaryKernels<SideCfg>::ToCanonicalHost &&
     Cfg::NumSimulations == SideCfg::NumSimulations);

/// The trace `trace` that a cell of the configuration `SideCfg` wrote on a face of a fault, as one
/// of the configuration `Cfg`: itself where both lay it out alike, otherwise converted into
/// `buffer`, which has the size of a trace.
template <typename Cfg, typename SideCfg>
const Real<Cfg>* faultTraceIn(const Real<SideCfg>* trace, Real<Cfg>* buffer) {
  static_assert(FaultTraceConvertible<Cfg, SideCfg>);
  if constexpr (SameFaultTraces<Cfg, SideCfg>) {
    return trace;
  } else {
    static_assert(std::is_same_v<CanonicalReal<Cfg>, CanonicalReal<SideCfg>>);
    alignas(Alignment) CanonicalReal<SideCfg> canonical[tensor::canonicalTrace<SideCfg>::size()];
    toCanonicalTrace<SideCfg>(trace, canonical);
    if constexpr (FamilyConvertible<Cfg, SideCfg>) {
      fromCanonicalTrace<Cfg>(canonical, buffer);
    } else {
      constexpr auto Family = FamilyOf<SideCfg>;
      static_assert(tensor::coupledCanonicalTrace<Cfg>::size(Family) ==
                    tensor::canonicalTrace<SideCfg>::size());
      static const auto HostPool = seissol::Pool<Cfg>::host();
      kernel::fromFaultCanonical<Cfg> krnl;
      krnl.bindGlobals(HostPool);
      krnl.coupledCanonicalTrace(Family) = canonical;
      krnl.faceTraceNeighbor = buffer;
      krnl.execute(Family);
    }
    return buffer;
  }
}

} // namespace seissol::kernels

namespace seissol::dr {

/**
 * Whether a fault can lie between cells of the configurations `First` and `Second`: both are media
 * that a fault can lie in, and this build has the kernels for a face in either configuration to
 * read the traces of a cell of the other one and to hand it the state it imposes. They exist
 * between the configurations that a run names; the variants of a single one never need them, as the
 * two sides of a face take the same variant.
 */
template <typename First, typename Second>
constexpr bool FaultConvertible =
    model::MaterialOf<First>::SupportsDR && model::MaterialOf<Second>::SupportsDR &&
    (std::is_same_v<First, Second> ||
     (First::NumSimulations == Second::NumSimulations &&
      generated::ConfigBoundaryKernels<First>::FaultHost[kernels::FamilyOf<Second>] &&
      generated::ConfigBoundaryKernels<Second>::FaultHost[kernels::FamilyOf<First>]));

/// Whether the same kernels exist on the device as well.
template <typename First, typename Second>
constexpr bool DeviceFaultConvertible =
    FaultConvertible<First, Second> &&
    (std::is_same_v<First, Second> ||
     (generated::ConfigBoundaryKernels<First>::FaultDevice[kernels::FamilyOf<Second>] &&
      generated::ConfigBoundaryKernels<Second>::FaultDevice[kernels::FamilyOf<First>]));

/// The same for two configurations of this build given by their ids.
bool faultConvertible(ConfigId first, ConfigId second);
bool deviceFaultConvertible(ConfigId first, ConfigId second);

} // namespace seissol::dr

namespace seissol::kernels {

/// Whether a face of a fault of the configuration `Cfg` reads of a side in the configuration
/// `SideCfg` the perturbation of the background stress that the cell of the side has at rest: next
/// to a damaged solid, where the face itself is not damaged. The background then belongs to the
/// initial stress of the fault (DynamicRupture::SideBackground).
template <typename Cfg, typename SideCfg>
constexpr bool TakesBackgroundOff = model::CarriesBackgroundStress<model::MaterialOf<SideCfg>> &&
                                    !model::CarriesBackgroundStress<model::MaterialOf<Cfg>>;

/// What a face of a fault needs of the material of the cell of one of its sides to read what the
/// cell has, in the reals and the layout of the configuration of the cell.
struct FaultSideData {
  /// DynamicRupture::SideLocalData, where the cell transports more than its state
  const void* localData{nullptr};
  /// FaultSides::RestTrace, of a side in another configuration than the face
  const void* restTrace{nullptr};
};

/// That of the side `side` (0 plus, 1 minus) of the face `face` of the layer `faces` of the
/// configuration `Cfg`, whose sides in another configuration are in `sides`.
template <typename Cfg>
FaultSideData faultSideData(const seissol::DynamicRupture::Layer& faces,
                            const FaultSides::Storage& sides,
                            std::size_t face,
                            std::size_t side);

/// Writes what a cell of the configuration `Cfg` on a side of a face of a fault transports, from
/// its degrees of freedom `dofs`, to `transported`: these themselves, but where it transports more
/// than its state. `data` belongs to the side.
template <typename Cfg>
void transportedOfDofs(const void* dofs, const FaultSideData& data, Real<Cfg>* transported);

/// Writes the trace on a face of a fault of the degrees of freedom `dofs` of the cell of one of its
/// sides, which computes in the configuration `config` and whose side `cellSide` the face is, to
/// `trace`: in the configuration `Cfg`, in the parametrisation of the cell, and less the background
/// stress of the cell where the face takes it off (TakesBackgroundOff). `data` belongs to the side.
template <typename Cfg>
void faultTraceOfDofs(ConfigId config,
                      std::size_t cellSide,
                      const void* dofs,
                      const FaultSideData& data,
                      Real<Cfg>* trace);

/// The same at the time `time` after the start of a step of the size `timestep`, from the traces of
/// the time derivatives that the cell wrote on the face, `faceDerivatives`.
template <typename Cfg>
void faultTraceAtTime(ConfigId config,
                      double time,
                      double timestep,
                      const void* faceDerivatives,
                      const FaultSideData& data,
                      Real<Cfg>* trace);

/**
 * @brief The faces of a fault of the configuration `Cfg` between two cells that do not compute in
 * the same configuration.
 *
 * Such a face computes in the configuration of one of its cells (dr::faultConfig()). To the
 * friction law it is a face as any other: the traces of a side in another configuration are
 * evaluated at the points in time of the face with the time basis of that side, converted into the
 * configuration of the face (faultTraceIn()), and read at the points of the face in space.
 *
 * The side takes the state the face imposes on it in its own configuration (FaultSides), and
 * applies it as at a face of its own. Where both compute at the same order, their points are the
 * same, and so is the state there (kernel::toFaultState, fromFaultState); if only one of them takes
 * a velocity less its own (FaultSubtractsOwnTrace), the change of the state goes over instead,
 * which is the same for both (toFaultChange, fromFaultChange). Otherwise, the change that the
 * friction law made to the state it read of the side goes the way back of the traces: the trace
 * that is the closest to it (toFaultChangeTrace), converted into the configuration of the side, at
 * the points of the side, where it adds to the state that the side has there itself
 * (fromFaultChangeTrace). On a plane face, the state is thus the same for both against the
 * functions of the face that both configurations have, and what the face takes out of the one cell
 * enters the other. On a curved one, where the coordinates of the fault turn from point to point,
 * no trace of the face is exactly a state of the friction law; a trace of the change errs by no
 * more than a part of the change, so a state that the friction law leaves alone stays as it is.
 *
 * Where the face computes at a lower order than the side, it does not see the part of the trace of
 * the side that only the higher order has. Without a flux of its own, this part would stay in the
 * cell and grow, so the side imposes on itself the state in which it leaves the cell through the
 * face as through an absorbing boundary (fromFaultChangeTraceAbsorbing). It is orthogonal to what
 * the face sees.
 *
 * The stress of a damaged side has a background that a face of another medium does not know: the
 * face reads the perturbation of it (TakesBackgroundOff). The side gets a change of its own state
 * back, which has the background in it.
 *
 * On a device, all sides in another configuration take each of these steps together, in a batch per
 * configuration of the side, and per side of the face, plus or minus (record()).
 */
template <typename Cfg>
class FaultConfigBoundary {
  public:
  using real = Real<Cfg>;

  /// The faces of the layer `faces`, whose sides in another configuration are in `sides`.
  FaultConfigBoundary(seissol::DynamicRupture::Layer& faces, FaultSides::Storage& sides);

  /// The positions in the layer of the faces with a side in another configuration.
  [[nodiscard]] const std::vector<std::size_t>& faces() const { return faces_; }

  /// Whether the face `face` of the layer has a side in another configuration.
  [[nodiscard]] bool contains(std::size_t face) const { return !faces_.empty() && contains_[face]; }

  /// Sets the size `timestep` of the next step, the points in time in it that the friction law is
  /// evaluated at, from the start of the step on, and the weights that it integrates over the step
  /// with there.
  void setStep(const std::vector<double>& timePoints,
               const std::vector<double>& timeWeights,
               double timestep);

  /// Writes the states of both sides of the face `face` at its points and at the points in time to
  /// DynamicRupture::QInterpolatedPlus and QInterpolatedMinus.
  void interpolate(std::size_t face) const;

  /// Hands the sides of the face `face` in another configuration the state that the friction law
  /// imposed on them in the step, for which interpolate() wrote what it read of them.
  void impose(std::size_t face) const;

  /// Hands the kernels of the device their constants, those of every configuration.
  void setDeviceGlobalData(GlobalDataStore& globalData) { globalData_ = &globalData; }

  /// The bytes of scratch memory on the device that the sides of the faces of the layer `faces` in
  /// another configuration take (DynamicRupture::SidesOnDevice).
  static std::size_t scratchBytes(seissol::DynamicRupture::Layer& faces);

  /// Records the batches of these sides, which are in `sides`, in the table of the layer.
  static void record(seissol::DynamicRupture::Layer& faces, FaultSides::Storage& sides);

  /// interpolate() on the device for all faces, with the batches that `table` holds; but only for
  /// the sides in another configuration, as those in the configuration of the faces are in the
  /// batches of all faces (kernels::DynamicRupture::batchedSpaceTimeInterpolation).
  void interpolateBatched(recording::ConditionalTable& table,
                          seissol::parallel::runtime::StreamRuntime& runtime) const;

  /// impose() on the device for all faces, with the batches that `table` holds.
  void imposeBatched(recording::ConditionalTable& table,
                     seissol::parallel::runtime::StreamRuntime& runtime) const;

  /// what the faces take in a step, besides the friction law
  [[nodiscard]] PerformanceEstimate metrics() const;

  private:
  /// What evaluates the traces that a side in the configuration `SideCfg` wrote in the step.
  template <typename SideCfg>
  struct SideCoefficients {
    //! at the points in time of the friction law
    std::vector<TimeCoefficients<SideCfg>> atPoints;
    //! integrated over the step as the friction law integrates
    TimeCoefficients<SideCfg> integral;
  };

  template <typename SideCfg>
  [[nodiscard]] const SideCoefficients<SideCfg>& coefficientsOf() const {
    return std::any_cast<const SideCoefficients<SideCfg>&>(coefficients_.at(configIdOf<SideCfg>()));
  }

  template <typename SideCfg>
  void interpolateSide(std::size_t face, std::size_t side) const;

  template <typename SideCfg>
  void imposeSide(std::size_t face, std::size_t side) const;

  /// Records the batches of the sides `side` (0 plus, 1 minus) in the configuration `SideCfg`,
  /// which take the scratch memory from `scratch` on; returns where that of the next ones starts.
  template <typename SideCfg>
  static std::uint8_t* recordSides(seissol::DynamicRupture::Layer& faces,
                                   FaultSides::Storage& sides,
                                   std::size_t side,
                                   std::uint8_t* scratch);

  /// Calls `function` for every batch that `table` holds for `kernel`: with the configuration of
  /// its sides, the batch, and which sides of the faces they are (0 plus, 1 minus).
  template <typename KernelNameT, typename F>
  void
      forEachBatch(KernelNameT kernel, recording::ConditionalTable& table, const F& function) const;

  /// interpolateSide() and imposeSide() for a batch, `batch`.
  template <typename SideCfg>
  void interpolateBatch(recording::BatchTable& batch,
                        std::size_t side,
                        seissol::parallel::runtime::StreamRuntime& runtime) const;

  template <typename SideCfg>
  void imposeBatch(recording::BatchTable& batch,
                   std::size_t side,
                   seissol::parallel::runtime::StreamRuntime& runtime) const;

  FaultSides::Storage* sides_;
  GlobalDataStore* globalData_{nullptr};

  std::vector<std::size_t> faces_;
  std::vector<bool> contains_;
  //! the weights of the points in time of the friction law, and their sum
  std::vector<double> timeWeights_;
  double duration_{0};
  //! the SideCoefficients of the configurations of the sides
  std::map<ConfigId, std::any> coefficients_;

  // of the faces of the layer, and there of the plus and the minus side
  const DRFaceInformation* faceInformation_;
  const DRGodunovData<Cfg>* godunovData_;
  const std::array<initializer::StoragePosition, 2>* otherSides_;
  std::array<void* const*, 2> timeDerivatives_;
  std::array<seissol::DynamicRupture::QInterpolatedTimeArray<Cfg>*, 2> qInterpolated_;
  std::array<const seissol::DynamicRupture::QInterpolatedArray<Cfg>*, 2> imposedStates_;
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FAULTCONFIGBOUNDARY_H_
