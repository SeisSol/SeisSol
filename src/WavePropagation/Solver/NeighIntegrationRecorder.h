// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NEIGHINTEGRATIONRECORDER_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NEIGHINTEGRATIONRECORDER_H_

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/BatchRecorders/Recorders.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "GeneratedCode/configboundary.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/IntegralExchange.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <array>
#include <cstddef>
#include <unordered_map>
#include <vector>

namespace seissol::recording {

/// Where the traces start that the correction of a layer evaluates from what the neighbors with a
/// larger time step wrote, in the memory of the `integrals` time integrals of the layer
/// (IntegralsOfLayer::count()), in reals: in place of these, which the prediction has made its
/// traces of by then; but behind them if the correction may read the integrals, or leave those of
/// the next step there.
template <typename Cfg>
std::size_t evaluatedTracesStart(std::size_t integrals, const CorrectionForm& form);

/// Records the batches of the neighbor integration of a layer of the configuration `Cfg`.
template <typename Cfg>
class NeighIntegrationRecorder : public AbstractRecorder {
  public:
  using real = Real<Cfg>;

  /// `deviceFaces` has the data of the faces of the boundary conditions of the layer on the device
  /// (see Boundary). With `integrals` for the correction of the form `form`, which has to outlive
  /// the recorder.
  NeighIntegrationRecorder(const BoundaryFacesOfLayer<Cfg>& deviceFaces,
                           const CorrectionForm& form,
                           const IntegralExchange& integrals)
      : deviceFaces_(deviceFaces), form_(form), integrals_(integrals) {}

  void record(LTS::Layer& layer) override;

  protected:
  void setUpContext(LTS::Layer& layer) override {
    configBoundaryBatches_.assign(builtConfigCount(), {});
    fromCanonical_ = {};
    converted_ = {};
    fromCoupledCanonical_ = {};
    coupledConverted_ = {};
    coupling_ = {};
    canonicalRegistry_.clear();
    configBoundaryScratchCounter_ = 0;
    AbstractRecorder::setUpContext(layer);
  }

  private:
  /// The trace of the neighbor on each face of each cell over the time step of the cell, which the
  /// corrector of the face reads: what the neighbor wrote there, the traction of a fault that hands
  /// the cell that (FaultHandsTraction), the pressure of a surface that does so
  /// (SurfaceHandsPressure), the trace of zeros of the layer on any other face without neighbor, or
  /// for a neighbor that takes a larger time step the traces of its time derivatives evaluated over
  /// the interval of the cell, into the scratch memory of the layer.
  void recordNeighborTraces();
  void recordFaceCorrectors();
  /// The correctors of the cells `cells`, which take the traces from the time integrals of the cell
  /// and of its neighbors (see IntegralExchange); `fluxTargets` has what the faces of each cell of
  /// the layer lift into, and `localIntegration` where it has the operators of its faces.
  void recordIntegralCorrectors(const std::vector<unsigned>& cells,
                                const std::vector<real*>& fluxTargets,
                                const std::vector<real*>& localIntegration);
  /// The correctors of the faces of a companion towards a medium of another kind (see
  /// kernels::CoupledCorrector); `fluxTargets` has what the faces of each cell lift into.
  void recordCoupledCorrectors(const std::vector<real*>& fluxTargets);
  /// The second run of the correctors of the cells with a face whose flux has a part in their own
  /// trace alone (CellLocalInformation::ownTraceFluxes), with that trace there and zeros elsewhere.
  void recordOwnTraceCorrectors(const std::vector<real*>& fluxTargets);
  /// The lifts of the states that faults impose (kernels::FaultLift).
  void recordDynamicRuptureFluxes();

  /// Records the face `face` of the cell `cell`, whose neighbor computes in another configuration
  /// (see kernels::ConfigBoundary): the trace of the neighbor in its configuration over the
  /// interval of the cell if it writes the traces of its time derivatives, its conversion into the
  /// canonical form, and from there into the configuration of the layer; each once per neighbor and
  /// face.
  void recordConfigBoundaryFace(std::size_t cell, std::size_t face);
  /// Sets the batches recordConfigBoundaryFace collected.
  void recordConfigBoundaryBatches();
  /// The next `bytes` of the scratch of the faces between configurations.
  void* allocateConfigBoundaryScratch(std::size_t bytes);

  BoundaryFacesOfLayer<Cfg> deviceFaces_;
  CorrectionForm form_;
  const IntegralExchange& integrals_;

  // over how many steps of the cells a neighbor with a larger time step wrote integrals apart from
  // each other (LtsSetup::neighborSubsteps), at most
  std::size_t substeps_{1};
  // per cell and face: the trace of the neighbor over the time step of the cell, in the first of
  // these steps, and by how many reals further it is in each next one; and the converted trace of a
  // neighbor whose face takes a corrector of its own, null where there is none (see
  // kernels::CoupledCorrector), with its family
  std::vector<std::array<real*, Cell::NumFaces>> neighborTraces_;
  std::vector<std::array<std::size_t, Cell::NumFaces>> neighborTraceSteps_;
  std::vector<std::array<real*, Cell::NumFaces>> coupledTraces_;
  std::vector<std::array<std::size_t, Cell::NumFaces>> coupledFamilies_;

  // the canonical forms, in the same precision for all configurations
  using Canonical = generated::ConfigBoundaryKernels<Cfg>::CanonicalReal;

  /// The pointers of the batches for the neighbors of one configuration, which
  /// recordConfigBoundaryFace() collects: from their derivatives up to the canonical forms of their
  /// time integrals.
  struct ConfigBoundaryBatches {
    // the traces of the time derivatives of the neighbors that take a larger time step, and their
    // traces over the interval of the cell
    std::vector<void*> derivatives;
    std::vector<void*> traces;
    // the traces of the neighbors to convert, for each of the steps `substeps_`, and their
    // canonical forms
    std::vector<std::vector<void*>> toCanonical;
    std::vector<Canonical*> canonical;
  };
  // per configuration of the neighbors
  std::vector<ConfigBoundaryBatches> configBoundaryBatches_;
  // the canonical forms, and their conversions
  std::vector<Canonical*> fromCanonical_;
  std::vector<real*> converted_;
  // the same per family of the neighbors of other families (see model::familyIndex), with the
  // coupling matrices of the faces but for a companion
  template <typename T>
  using PerFamily = std::array<std::vector<T>, model::FamilyCount>;
  PerFamily<Canonical*> fromCoupledCanonical_;
  PerFamily<real*> coupledConverted_;
  PerFamily<real*> coupling_;
  // the canonical form of what each neighbor wrote on a face
  std::unordered_map<const void*, Canonical*> canonicalRegistry_;
  std::size_t configBoundaryScratchCounter_{0};
};

} // namespace seissol::recording

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NEIGHINTEGRATIONRECORDER_H_
