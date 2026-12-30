// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LOCALINTEGRATIONRECORDER_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LOCALINTEGRATIONRECORDER_H_

#include "Core/Common/Real.h"
#include "Core/Kernels/BatchRecorders/Recorders.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "WavePropagation/Solver/CellData.h"

#include <cstddef>
#include <vector>

namespace seissol::recording {

/// Records the batches of the local integration of a layer of the configuration `Cfg`.
template <typename Cfg>
class LocalIntegrationRecorder : public AbstractRecorder {
  public:
  using real = Real<Cfg>;

  /// With the gravitational acceleration `g` of the free surface with gravity, and the data of the
  /// faces of the boundary conditions of the layer it records on the host and on the device (see
  /// Boundary).
  LocalIntegrationRecorder(double g,
                           const BoundaryFacesOfLayer<Cfg>& hostFaces,
                           const BoundaryFacesOfLayer<Cfg>& deviceFaces)
      : g_(g), hostFaces_(hostFaces), deviceFaces_(deviceFaces) {}

  void record(LTS::Layer& layer) override;

  protected:
  double g_{9.81};
  BoundaryFacesOfLayer<Cfg> hostFaces_;
  BoundaryFacesOfLayer<Cfg> deviceFaces_;

  private:
  void recordTimeAndVolumeIntegrals();
  /// What the cells leave on their faces (kernels::FaceOutputs): the traces of their time integrals
  /// on all four, the traces of their time derivatives where a face takes them, the traces summed
  /// over the steps of a neighbor that takes fewer (see LtsSetup::faceBuffer), and by how much a
  /// step moves the faces of the surface.
  void recordFaceOutputs();

  // per cell: its time integral and its time derivatives, in the scratch memory of the layer, and
  // what its faces lift into (fluxTargetOf)
  std::vector<real*> idofsPtrs_;
  std::vector<real*> dQPtrs_;
  std::vector<real*> fluxTargets_;
};

} // namespace seissol::recording

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LOCALINTEGRATIONRECORDER_H_
