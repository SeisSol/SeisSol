// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_CURVEDSPLIT_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_CURVEDSPLIT_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/Operands.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/Storage.h"

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#endif

namespace seissol::kernels {

/**
 * The volume term of a cell of the configuration `Cfg` whose cells may be curved (Curvilinear).
 *
 * Such a cell is weight-adjusted with the weight J W, J its Jacobian determinant: it is tested
 * with the basis, its faces lift their fluxes without material and with the surface Jacobian alone
 * into its flux buffer, and the inverse weight it applies there carries 1 / J at every point (see
 * initializer::CurvedCell). Its volume term goes through the weight as well, in the split form:
 * the rows of the momentum in the weak form, the others in the strong form. In the energy, the two
 * volume terms then cancel at every point the rules have, and the faces leave the dissipation of
 * the flux; the strong form alone leaves a remainder there, the error of the rules on the
 * divergence theorem of a curved cell, with which it grows.
 *
 * So the predictor of the cell forms no volume term, on a device neither, and the local integral
 * forms it from the time integral into the flux buffer of the cell (kernel::splitVolume), on a
 * device for all cells of a layer at once. The faces of its momentum rows lift the flux of the
 * state at the face, those of the others its difference to the one of the cell's own trace (see
 * initializer::InterfaceFace). A constant state gives nothing, and in a straight-sided cell the
 * split form is the strong form.
 *
 * A source term, where the medium has one and the solver applies it together with the volume term
 * (the drag of the fluid in a porous medium), needs no weight: J cancels in the rate it gives at
 * every point. The kernel adds it to the field itself.
 *
 * A class of its own, so that a build without the kernels never instantiates what names their
 * operands.
 */
template <bool Enabled, typename Cfg>
class CurvedSplit {
  public:
  using real = Real<Cfg>;
  using KernelT = kernel::splitVolume<Cfg>;
#ifdef ACL_DEVICE
  using DeviceKernelT = kernel::gpu_splitVolume<Cfg>;
#endif

  void setGlobalData(const CompoundGlobalData<Cfg>& global) {
    bindGlobals(*global.onHost);
#ifdef ACL_DEVICE
    devicePrototype_.bindGlobals(*global.onDevice);
#endif
  }

  void bindGlobals(const GlobalData<Cfg>& global) { prototype_.bindGlobals(global); }

  /// Adds the volume term of the cell, from its time integral `timeIntegrated`, to its flux buffer,
  /// and the source term that comes with it to `field`, what the step adds to the field.
  void apply(const real* timeIntegrated, LTS::Ref<Cfg>& data, real* field) const {
    apply(timeIntegrated,
          data.template get<LTS::LocalIntegration>(),
          data.template get<LTS::FluxBuffer>(),
          field);
  }

  /// The same, with what the cell carries handed over one by one.
  void apply(const real* timeIntegrated,
             const LocalIntegrationData<Cfg>& localIntegration,
             real* fluxBuffer,
             real* field) const {
    KernelT krnl = prototype_;
    bindOperands<Cfg>(krnl,
                      operand<tensor::I>(timeIntegrated),
                      operand<tensor::fluxBuffer>(fluxBuffer),
                      // (the solver of the anelastic media applies its source term by itself)
                      operand<tensor::Q>(field),
                      heldBy(localIntegration));
    krnl.execute();
  }

  /// The same for the cells of a layer, on the device: by the batch of its cells, whose flux
  /// buffers are what their faces lift into (recording::LocalIntegrationRecorder).
  void applyBatched(SEISSOL_GPU_PARAM recording::ConditionalTable& table,
                    SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime) const {
#ifdef ACL_DEVICE
    using namespace seissol::recording;
    const ConditionalKey key(KernelNames::Time || KernelNames::Volume);
    if (table.contains(key)) {
      DeviceKernelT krnl = devicePrototype_;
      bindOperandsBatched<Cfg>(
          krnl,
          table[key],
          operand<tensor::I>(inner_keys::Wp::Id::Idofs),
          operand<tensor::fluxBuffer>(inner_keys::Wp::Id::FluxTarget),
          operand<tensor::Q>(inner_keys::Wp::Id::Dofs),
          heldBy<LocalIntegrationData<Cfg>>(inner_keys::Wp::Id::LocalIntegrationData));
      runBatched<Cfg>(krnl, runtime);
    }
#endif
  }

  /// What the volume term of such a cell costs.
  [[nodiscard]] static PerformanceEstimate metrics() {
    return SEISSOL_KERNEL_ESTIMATE(kernel::splitVolume<Cfg>, kernel::gpu_splitVolume<Cfg>)();
  }

  private:
  KernelT prototype_;
#ifdef ACL_DEVICE
  DeviceKernelT devicePrototype_;
#endif
};

template <typename Cfg>
class CurvedSplit<false, Cfg> {
  public:
  using real = Real<Cfg>;

  void setGlobalData(const CompoundGlobalData<Cfg>& /*global*/) {}
  void bindGlobals(const GlobalData<Cfg>& /*global*/) {}
  void apply(const real* /*timeIntegrated*/, LTS::Ref<Cfg>& /*data*/, real* /*field*/) const {}
  void apply(const real* /*timeIntegrated*/,
             const LocalIntegrationData<Cfg>& /*localIntegration*/,
             real* /*fluxBuffer*/,
             real* /*field*/) const {}
  void applyBatched(recording::ConditionalTable& /*table*/,
                    parallel::runtime::StreamRuntime& /*runtime*/) const {}
  [[nodiscard]] static PerformanceEstimate metrics() { return {}; }
};

/// The one of the configuration `Cfg` in this build.
template <typename Cfg>
using CurvedSplitT = CurvedSplit<Curvilinear<Cfg>, Cfg>;

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_CURVEDSPLIT_H_
