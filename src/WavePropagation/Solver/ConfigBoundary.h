// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_CONFIGBOUNDARY_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_CONFIGBOUNDARY_H_

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Kernels/OperandOf.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/configboundary.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <any>
#include <array>
#include <cstddef>
#include <optional>
#include <type_traits>
#include <vector>
#include <yateto.h>

namespace seissol::kernels {

/**
 * @brief Whether the trace a face neighbor of the configuration `NeighborCfg` writes on the shared
 * face converts into the configuration `Cfg` of the cell.
 *
 * The corrector of the face reads the trace of the neighbor's time integral on the face, in the
 * face basis (see kernels::applyFaceCorrectors). The conversion goes through the canonical form of
 * the family of both configurations (the configurations whose materials pose the Riemann problem in
 * the same quantities, and that fuse the same number of simulations): toCanonical of the neighbor
 * pads its trace to the face basis of the largest order of the family in the build, selects the
 * quantities of the Riemann problem and widens it to the precision of the canonical forms
 * (CanonicalReal); fromCanonical of the cell projects it to the face basis of the cell and narrows
 * it to the precision of the cell. Both sides write their traces in the same parametrisation of the
 * face, so the conversion needs no side. Quantities of the cell outside the canonical form, such as
 * memory variables, are zero. The code generator generates both kernels for the configurations of
 * a family that has more than one configuration in the build.
 *
 * Configurations of different families pose the Riemann problem in different quantities, but
 * their families are coupled: fromCoupledCanonical of the cell converts from the canonical form of
 * the family of the neighbor instead (the kernel and its tensors are indexed by
 * model::familyIndex of the neighbor), with the coupling matrix of the face (LTS::Coupling): the
 * contribution of the neighbor to the Godunov state at the face, in the quantities of the cell
 * (model::coupledNeighborMap). The flux matrix of the cell for the side of the neighbor at such a
 * face (AminusT) is its own flux alone; the corrector applies it to the converted trace apart from
 * the jump of the two traces, for which the neighbor's trace is zero there (see
 * kernels::applyFaceCorrectors).
 *
 * A companion, i.e. a configuration whose material varies inside a cell or whose cells may be
 * curved, has no such matrix of the side of the neighbor, and neither has a damaged solid, whose
 * flux is no matrix of its state. Their faces towards another family take a corrector of their own
 * (CoupledCorrectors): fromCoupledCanonical hands it the trace of the neighbor in the neighbor's
 * quantities (coupledTrace), and kernel::coupledCorrector applies the state at the face at every
 * point of it, in the interface variables there (model::interfaceState), with the matrices of
 * CouplingLayout.
 *
 * A damaged solid is a family of its own, and the canonical form of its family is all that its
 * cells transport. The stress they evaluate has the background stress of their initial strain in
 * it, which the cells of the other families do not carry: a face between the two takes it off the
 * traces (generated::ConfigBoundaryKernels::CoupledBackground), with a row of the coupling matrix
 * more, or with what it makes of the state at the points of the face (CouplingLayout).
 */
template <typename Cfg, typename NeighborCfg>
constexpr bool FamilyConvertible =
    generated::ConfigBoundaryKernels<Cfg>::Host &&
    generated::ConfigBoundaryKernels<NeighborCfg>::Host &&
    model::SameFamily<model::MaterialOf<Cfg>, model::MaterialOf<NeighborCfg>> &&
    Cfg::NumSimulations == NeighborCfg::NumSimulations;

/// The family of the configuration `Cfg` among the families of the code generator.
template <typename Cfg>
constexpr std::size_t FamilyOf = model::familyIndex<model::MaterialOf<Cfg>>();

/// Whether the faces of a cell of the configuration `Cfg` towards a medium of another kind take a
/// corrector of their own (a companion, a damaged solid), rather than the matrices of the two sides
/// (see above).
template <typename Cfg>
constexpr bool CoupledCorrectors = generated::ConfigBoundaryKernels<Cfg>::CoupledCorrectors;

/// Whether this build has such a corrector for the configuration `Cfg`: whether there is a medium
/// of another kind that its cells can be next to.
template <typename Cfg>
constexpr bool HasCoupledCorrector = [] {
  for (const bool host : generated::ConfigBoundaryKernels<Cfg>::CorrectorHost) {
    if (host) {
      return CoupledCorrectors<Cfg>;
    }
  }
  return false;
}();

/// The conversion of Convertible between configurations of different families.
template <typename Cfg, typename NeighborCfg>
constexpr bool CoupledConvertible =
    FamilyOf<Cfg> != FamilyOf<NeighborCfg> && FamilyOf<Cfg> != model::NoFamily &&
    FamilyOf<NeighborCfg> != model::NoFamily &&
    generated::ConfigBoundaryKernels<Cfg>::CoupledHost[FamilyOf<NeighborCfg>] &&
    generated::ConfigBoundaryKernels<NeighborCfg>::ToCanonicalHost &&
    Cfg::NumSimulations == NeighborCfg::NumSimulations;

/// Whether the trace of a neighbor converts at all: within a family (see
/// FamilyConvertible), or between two that are coupled (see CoupledConvertible).
template <typename Cfg, typename NeighborCfg>
constexpr bool Convertible =
    FamilyConvertible<Cfg, NeighborCfg> || CoupledConvertible<Cfg, NeighborCfg>;

/// Whether a regular face of a cell of the configuration `Cfg` towards a neighbor of the
/// configuration `NeighborCfg` takes a corrector of its own (CoupledCorrectors): towards every
/// other family, and where the scalars that the faces of an isotropic solid carry at their points
/// (NodalFlux) cannot state the flux, towards an anisotropic one.
template <typename Cfg, typename NeighborCfg>
constexpr bool TakesCorrector =
    CoupledCorrectors<Cfg> &&
    (CoupledConvertible<Cfg, NeighborCfg> ||
     (FamilyConvertible<Cfg, NeighborCfg> &&
      generated::ConfigBoundaryKernels<Cfg>::CorrectorHost[FamilyOf<Cfg>] &&
      std::is_same_v<model::RiemannMaterialOf<model::MaterialOf<NeighborCfg>>,
                     model::AnisotropicMaterial>));

/// The precision of the canonical forms of all families: double if a configuration of the build
/// computes in double precision, single otherwise.
template <typename Cfg>
using CanonicalReal = generated::ConfigBoundaryKernels<Cfg>::CanonicalReal;

/// Whether the conversion of Convertible exists on the device as well.
template <typename Cfg, typename NeighborCfg>
constexpr bool DeviceConvertible =
    ((FamilyConvertible<Cfg, NeighborCfg> && generated::ConfigBoundaryKernels<Cfg>::Device &&
      generated::ConfigBoundaryKernels<NeighborCfg>::Device) ||
     (CoupledConvertible<Cfg, NeighborCfg> &&
      generated::ConfigBoundaryKernels<Cfg>::CoupledDevice[FamilyOf<NeighborCfg>] &&
      generated::ConfigBoundaryKernels<NeighborCfg>::ToCanonicalDevice)) &&
    (!TakesCorrector<Cfg, NeighborCfg> ||
     generated::ConfigBoundaryKernels<Cfg>::CorrectorDevice[FamilyOf<NeighborCfg>]);

/**
 * What a face of a cell of the configuration `Cfg` that takes a corrector of its own keeps
 * (LTS::Coupling), one after the other, at every point of the face: the scaled outward normal, by
 * its components (faceNormal), and the matrices that make the state at the face, less the part of
 * it that the volume term of the cell has already, out of the interface variables of the cell
 * (couplingOwn) and of its neighbor (couplingNeighbor, by the family of the neighbor); and where
 * one of the two is a damaged solid, what its background stress makes of that per unit of time
 * (couplingBackground). See initializer::InterfaceFace.
 */
template <typename Cfg>
struct CouplingLayout {
  static constexpr std::size_t NormalOffset = 0;
  static constexpr std::size_t NormalStride = tensor::faceNormal<Cfg>::size(0);
  static constexpr std::size_t OwnOffset = NormalOffset + Cell::Dim * NormalStride;
  static constexpr std::size_t NeighborOffset = OwnOffset + tensor::couplingOwn<Cfg>::size();

  /// Whether a face towards a neighbor of the family `family` takes the background stress of a
  /// damaged solid off the traces.
  static constexpr bool background(std::size_t family) {
    return generated::ConfigBoundaryKernels<Cfg>::CoupledBackground[family];
  }

  static constexpr std::size_t backgroundOffset(std::size_t family) {
    return NeighborOffset + tensor::couplingNeighbor<Cfg>::size(family);
  }

  /// The reals a face towards a neighbor of the family `family` takes.
  static constexpr std::size_t size(std::size_t family) {
    return backgroundOffset(family) +
           (background(family) ? kernels::size<tensor::couplingBackground<Cfg>>() : 0);
  }

  /// Where the operands of the corrector of a face towards a neighbor of the family `family` start
  /// (see kernels::laidOutAs).
  static constexpr std::size_t offsetOf(OperandOf<Cfg, tensor::faceNormal> /*operand*/,
                                        std::size_t /*family*/,
                                        std::size_t d) {
    return NormalOffset + d * NormalStride;
  }
  static constexpr std::size_t offsetOf(OperandOf<Cfg, tensor::couplingOwn> /*operand*/,
                                        std::size_t /*family*/) {
    return OwnOffset;
  }
  static constexpr std::size_t offsetOf(OperandOf<Cfg, tensor::couplingNeighbor> /*operand*/,
                                        std::size_t /*family*/,
                                        std::size_t /*member*/) {
    return NeighborOffset;
  }
  static constexpr std::size_t offsetOf(OperandOf<Cfg, tensor::couplingBackground> /*operand*/,
                                        std::size_t family) {
    return backgroundOffset(family);
  }
};

/// Whether the corrector of some face of the cells of the configuration `Cfg` depends on the length
/// of the interval its traces are over: where it takes the background stress of a damaged solid
/// off (CouplingLayout::background).
template <typename Cfg>
constexpr bool CorrectorTakesInterval = [] {
  if constexpr (HasCoupledCorrector<Cfg>) {
    for (const bool background : generated::ConfigBoundaryKernels<Cfg>::CoupledBackground) {
      if (background) {
        return true;
      }
    }
  }
  return false;
}();

/// The reals of what a face of a cell of the configuration `Cfg` towards a neighbor of the family
/// `family` keeps of the coupling of both (LTS::Coupling): the coupling matrix, or what a corrector
/// of its own takes (CouplingLayout); zero if there is none.
template <typename Cfg>
constexpr std::size_t couplingSize(std::size_t family) {
  using Kernels = generated::ConfigBoundaryKernels<Cfg>;
  if constexpr (HasCoupledCorrector<Cfg>) {
    return Kernels::CorrectorHost[family] || Kernels::CorrectorDevice[family]
               ? CouplingLayout<Cfg>::size(family)
               : 0;
  } else if constexpr (std::is_void_v<tensor::coupling<Cfg>>) {
    return 0;
  } else {
    return Kernels::CoupledHost[family] || Kernels::CoupledDevice[family]
               ? tensor::coupling<Cfg>::size(family)
               : 0;
  }
}

/// The reals of the largest trace of a neighbor that a cell of the configuration `Cfg` reads: one
/// of its own configuration, or where its faces take correctors of their own, one in the quantities
/// of another family (coupledTrace).
template <typename Cfg>
constexpr std::size_t neighborTraceSize() {
  if constexpr (HasCoupledCorrector<Cfg>) {
    std::size_t size = SolverOf<Cfg>::FaceTraceSize;
    for (std::size_t family = 0; family < yateto::numFamilyMembers<tensor::coupledTrace<Cfg>>();
         ++family) {
      size = std::max<std::size_t>(size, tensor::coupledTrace<Cfg>::size(family));
    }
    return size;
  } else {
    return SolverOf<Cfg>::FaceTraceSize;
  }
}

/// Whether the face `face` of a cell of the configuration `Cfg` with the information
/// `cellInformation` keeps something of its own of the coupling to its neighbor (LTS::Coupling):
/// the neighbor is of another family, in another configuration, or takes a corrector of its own
/// (TakesCorrector). If so, `family` is set to the family of the neighbor.
template <typename Cfg>
bool coupledFace(const CellLocalInformation& cellInformation,
                 std::size_t face,
                 std::size_t* family = nullptr);

/// Whether the conversion from the configuration `neighbor` into `cell` exists (Convertible).
bool convertible(ConfigId cell, ConfigId neighbor);

/// Whether the conversion from the configuration `neighbor` into `cell` exists on the device.
bool deviceConvertible(ConfigId cell, ConfigId neighbor);

/// Whether every cell of the configuration `config` lifts its fluxes without the material and
/// applies the inverse weight of its medium afterwards (AlwaysWeightAdjusted).
bool alwaysWeightAdjusted(ConfigId config);

/// Whether a cell of the configuration `cell` lifts its fluxes without the material and applies the
/// inverse weight of its medium afterwards (WeightAdjustable) because of a regular face towards a
/// neighbor of the configuration `neighbor`: the corrector of such a face (TakesCorrector) has no
/// other form.
bool weightAdjustedTowards(ConfigId cell, ConfigId neighbor);

/// Whether a cell of the configuration `cell` reads what a neighbor of the configuration `neighbor`
/// writes on their common face as it is, without a conversion: where the two are one
/// configuration, or variants of one (see OperatorVariant) whose traces and traces of the time
/// derivatives are laid out alike, and where the neighbor is no configuration (no neighbor).
bool traceCompatible(ConfigId cell, ConfigId neighbor);

namespace configboundary {

/// The batch of the traces of the neighbors of the configuration `neighbor` that take a larger
/// time step, evaluated over the interval of the cell from the traces of their time derivatives.
recording::ConditionalKey timeKey(ConfigId neighbor);

/// The batch of the conversion of the traces of the neighbors of the configuration `neighbor` into
/// the canonical form.
recording::ConditionalKey toCanonicalKey(ConfigId neighbor);

/// The batch of the conversion from the canonical form.
recording::ConditionalKey fromCanonicalKey();

/// The batch of the conversion from the canonical form of the coupled family `family`.
recording::ConditionalKey fromCoupledCanonicalKey(std::size_t family);

/// The batch of the correctors of the faces `face` of the cells that are towards a neighbor of the
/// family `family` and take one of their own (CoupledCorrector).
recording::ConditionalKey correctorKey(std::size_t face, std::size_t family);

/// The alignment of each part of the device scratch of a face.
constexpr std::size_t ScratchAlignment = 256;

/// `bytes`, rounded up to the alignment of the scratch.
constexpr std::size_t alignScratch(std::size_t bytes) {
  return (bytes + ScratchAlignment - 1) / ScratchAlignment * ScratchAlignment;
}

} // namespace configboundary

/**
 * @brief The faces of the cells of the configuration `Cfg` whose neighbor computes in another
 * configuration.
 *
 * What such a neighbor writes on the face is in its own configuration: the trace of its time
 * integral, or the traces of its time derivatives where it takes a larger time step. The trace over
 * the interval of the cell is evaluated there, with the time basis of the solver of the neighbor,
 * and converted into the configuration of the cell.
 */
template <typename Cfg>
class ConfigBoundary {
  public:
  using real = Real<Cfg>;

  ConfigBoundary() = default;

  /// The boundaries towards the cells of all other configurations in `configs`.
  explicit ConfigBoundary(const std::vector<ConfigId>& configs);

  /// Whether no cell of the configuration `Cfg` can have a neighbor of another configuration.
  [[nodiscard]] bool empty() const { return empty_; }

  /**
   * Sets the time intervals of the next neighbor integration: the time step `timestep` of the
   * cluster, and for a neighbor with a larger time step, the part of its time step from
   * `subTimeStart` on, with `neighborTimestep` being its whole time step.
   */
  void setIntervals(double timestep, double subTimeStart, double neighborTimestep);

  /**
   * For the faces of a cell with `cellInformation` whose neighbor computes in another
   * configuration: evaluates what the neighbor wrote there (`faceNeighbors`) over the interval of
   * the cell and converts it into `traceBuffers`, each of neighborTraceSize(). A neighbor of the
   * same family has its trace pointed to by `neighborTraces`; a neighbor of another family, which
   * takes the coupling matrix of the face (`coupling`), by `coupledTraces`, with `zeroTrace` in
   * `neighborTraces` (see kernels::applyFaceCorrectors), and so does any neighbor whose face takes
   * a corrector of its own (TakesCorrector). The other faces are left as they are.
   */
  void computeNeighborTraces(const CellLocalInformation& cellInformation,
                             const std::array<real*, Cell::NumFaces>& coupling,
                             const std::array<void*, Cell::NumFaces>& faceNeighbors,
                             const real* zeroTrace,
                             const std::array<real*, Cell::NumFaces>& traceBuffers,
                             std::array<const real*, Cell::NumFaces>& neighborTraces,
                             std::array<const real*, Cell::NumFaces>& coupledTraces) const;

  /**
   * The bytes of device scratch that a face of a cell towards a neighbor of the configuration
   * `neighbor` takes at most: for the trace of the neighbor in its configuration, in the canonical
   * form, and converted into the configuration of the cell.
   */
  static std::size_t scratchBytes(ConfigId neighbor);

  /// Sets the constants the device kernels of the configuration `NeighborCfg` read.
  template <typename NeighborCfg>
  void setDeviceGlobalData(const GlobalData<NeighborCfg>* globalData) {
    devicePools_.at(configIdOf<NeighborCfg>()) = globalData;
  }

  /**
   * The batched counterpart of computeNeighborTraces for the cells of a layer, with the batches
   * that `table` holds (see NeighIntegrationRecorder): evaluates the traces of the neighbors of
   * other configurations that take a larger time step in their configuration, converts all of them
   * into the canonical form of their family, and from there into the configuration of the cells.
   */
  void computeBatchedNeighborTraces(recording::ConditionalTable& table,
                                    seissol::parallel::runtime::StreamRuntime& runtime) const;

  private:
  /// What integrates the evolution of the neighbors of one configuration, as of the last
  /// setIntervals().
  struct Neighbor {
    // the coefficients of the time basis of the neighbor for the sub-interval of a larger time step
    // of the neighbor (LTS): its TimeCoefficients<NeighborCfg>, what its time kernel takes
    std::any subtimeCoeffs;
  };

  /// Evaluates what the neighbor of the configuration `NeighborCfg` wrote on the face `face`
  /// (`faceNeighbor`) over the interval of the cell, of the length `interval`, and converts it into
  /// `traceBuffer`, with the coupling matrix of the face `coupling` if the neighbor is of another
  /// family.
  template <typename NeighborCfg>
  static void computeNeighborTrace(const CellLocalInformation& cellInformation,
                                   std::size_t face,
                                   const Neighbor& neighbor,
                                   double interval,
                                   const real* coupling,
                                   const void* faceNeighbor,
                                   real* traceBuffer);

  /// The batched counterpart of computeNeighborTrace, up to the canonical form.
  template <typename NeighborCfg>
  void computeBatchedCanonical(recording::ConditionalTable& table,
                               const Neighbor& neighbor,
                               seissol::parallel::runtime::StreamRuntime& runtime) const;

  // indexed by the configuration of the neighbor
  std::vector<std::optional<Neighbor>> neighbors_;
  // the constants of the device kernels, as the GlobalData of each configuration
  std::vector<const void*> devicePools_;
  // the length of the interval of the cell that the traces integrate over (see setIntervals)
  double interval_{};
  bool empty_{true};
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_CONFIGBOUNDARY_H_
