// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_CURVEDSPLIT_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_CURVEDSPLIT_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "GeneratedCode/kernel.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/StarOperands.h"
#include "WavePropagation/Solver/Storage.h"

#include <cstddef>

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
 * So the cell leaves out the volume term of the predictor and forms its own from its time integral
 * into its flux buffer (kernel::splitVolume). The faces of its momentum rows lift the flux of the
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

  void setGlobalData(const CompoundGlobalData<Cfg>& global) { bindGlobals(*global.onHost); }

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
    krnl.I = timeIntegrated;
    krnl.fluxBuffer = fluxBuffer;
    for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
      krnl.referenceGradients(dim) = localIntegration.referenceGradients[dim];
    }
    krnl.jacobian = localIntegration.jacobian;
    // the solver of the anelastic media applies its source term by itself
    if constexpr (requires { krnl.Q; }) {
      krnl.Q = field;
      kernels::bindSourceOperands(krnl, localIntegration);
    }
    krnl.execute();
  }

  /// What the volume term of such a cell costs.
  [[nodiscard]] static PerformanceEstimate metrics() {
    return PerformanceEstimate::fromKernel<KernelT>();
  }

  private:
  KernelT prototype_;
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
  [[nodiscard]] static PerformanceEstimate metrics() { return {}; }
};

/// The one of the configuration `Cfg` in this build.
template <typename Cfg>
using CurvedSplitT = CurvedSplit<Curvilinear<Cfg>, Cfg>;

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_CURVEDSPLIT_H_
