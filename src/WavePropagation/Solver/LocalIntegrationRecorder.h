// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LOCALINTEGRATIONRECORDER_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LOCALINTEGRATIONRECORDER_H_

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/BatchRecorders/Recorders.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/IntegralExchange.h"

#include <cstddef>
#include <limits>
#include <vector>

namespace seissol::recording {

/// The cells of a layer, by their numbers, and what the predictor does with their time derivatives
/// on the device.
struct PredictorCells {
  /// writes them out, into the scratch memory of the layer
  std::vector<unsigned> writing;
  /// keeps them in the kernel (see SpacetimeKernel::KeepsDerivativesOnDevice)
  std::vector<unsigned> keeping;
  /// keeps them as well, and writes the integrals over the steps of a neighbor along (see
  /// IntegralsOfLayer::dividing)
  std::vector<unsigned> dividing;
};

/// The predictor writes the time derivatives of all cells out (see derivativeKeepingThreshold()).
constexpr std::size_t NeverKeepDerivatives = std::numeric_limits<std::size_t>::max();

/**
 * From how many cells of a layer on the predictor of `config` keeps the time derivatives that
 * nobody reads, where other cells of the layer write theirs out: keeping them saves their way to
 * the memory, but takes a launch of its own. In a layer without cells that write, it keeps them
 * with any number of cells; and with NeverKeepDerivatives, it never does, for a device on which the
 * kernel that keeps them is not the faster one. How much there is to save depends on the device:
 * solver::chooseDerivativeKeeping() measures it. NeverKeepDerivatives until something else is set.
 */
std::size_t derivativeKeepingThreshold(ConfigId config);

/// Sets derivativeKeepingThreshold(), before the layers get their scratch memory and their batches.
void setDerivativeKeepingThreshold(ConfigId config, std::size_t cells);

/// Divides the cells of a layer of the configuration `Cfg`: the predictor writes the derivatives
/// out that somebody reads (see needsDerivatives), other than for the integrals that neighbors take
/// from `integrals`, which it writes itself then. It writes them out for all cells where the kernel
/// cannot keep them, or where that does not pay off (see derivativeKeepingThreshold()).
template <typename Cfg>
PredictorCells predictorCells(LTS::Layer& layer, const IntegralExchange& integrals);

/// Records the batches of the local integration of a layer of the configuration `Cfg`.
template <typename Cfg>
class LocalIntegrationRecorder : public AbstractRecorder {
  public:
  using real = Real<Cfg>;

  /// With the gravitational acceleration `g` of the free surface with gravity, and the data of the
  /// faces of the boundary conditions of the layer it records on the host and on the device (see
  /// Boundary). `integrals` tells whose traces nobody reads, and has to outlive the recorder.
  LocalIntegrationRecorder(double g,
                           const BoundaryFacesOfLayer<Cfg>& hostFaces,
                           const BoundaryFacesOfLayer<Cfg>& deviceFaces,
                           const IntegralExchange& integrals)
      : g_(g), hostFaces_(hostFaces), deviceFaces_(deviceFaces), integrals_(integrals) {}

  void record(LTS::Layer& layer) override;

  protected:
  double g_{9.81};
  BoundaryFacesOfLayer<Cfg> hostFaces_;
  BoundaryFacesOfLayer<Cfg> deviceFaces_;
  const IntegralExchange& integrals_;

  private:
  void recordTimeAndVolumeIntegrals();
  /// The integrals of whole cells for the correctors of their neighbors, beside the time integrals
  /// (see IntegralExchange): the sums, and what the predictor does not write itself of those over
  /// the steps of a neighbor, as for the cells `written`, whose derivatives are in the memory.
  void recordIntegralsForNeighbors(const std::vector<unsigned>& written);
  /// What the cells leave on their faces (kernels::FaceOutputs): the traces of their time integrals
  /// on all four, the traces of their time derivatives where a face takes them, the traces summed
  /// over the steps of a neighbor that takes fewer (see LtsSetup::faceBuffer), and by how much a
  /// step moves the faces of the surface.
  void recordFaceOutputs();

  // per cell: its time integral and its time derivatives (null where the predictor does not write
  // them out), in the scratch memory of the layer, and what its faces lift into (fluxTargetOf)
  std::vector<real*> idofsPtrs_;
  std::vector<real*> dQPtrs_;
  std::vector<real*> fluxTargets_;
};

} // namespace seissol::recording

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LOCALINTEGRATIONRECORDER_H_
