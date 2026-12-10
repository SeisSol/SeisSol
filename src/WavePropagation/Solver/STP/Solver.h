// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STP_SOLVER_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STP_SOLVER_H_

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Kernels/Common.h"
#include "Core/Numerical/TimeBasis.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/TimeCoefficients.h"

#include <cstddef>
#include <variant>

namespace seissol::kernels::solver::linearck {
template <typename Cfg>
class Local;
template <typename Cfg>
class Neighbor;
} // namespace seissol::kernels::solver::linearck

namespace seissol::kernels::solver::stp {

template <typename Cfg>
class Spacetime;
template <typename Cfg>
class Time;

template <typename Cfg>
struct STPLocalData;

/// The solver as a configuration `Cfg` runs it, with the kernels of `Cfg`.
template <typename Cfg>
struct Solver {
  using SpacetimeKernelT = Spacetime<Cfg>;
  using TimeKernelT = Time<Cfg>;
  using LocalKernelT = linearck::Local<Cfg>;
  using NeighborKernelT = linearck::Neighbor<Cfg>;

  /// The time basis the cells expand their state in (the Legendre basis of the space-time
  /// predictor), and the coefficients its operations take (see StateTimeBasis).
  using TimeBasis = StateTimeBasis<seissol::numerical::LegendreBasis<Real<Cfg>>,
                                   Real<Cfg>,
                                   Cfg::ConvergenceOrder>;

  static constexpr FaceTypeSupport implementsFaceType(FaceType faceType) {
    if (faceType == FaceType::FreeSurfaceGravity) {
      // The surface elevation is built up from the Taylor derivative family dQ, which the
      // space-time predictor does not produce.
      return faceTypeUnsupported("the space-time predictor provides no Taylor derivatives");
    }
    return faceTypeSupported();
  }

  /// Only the linear Cauchy-Kovalevskaya solver puts memory variables on the quantity axis.
  static constexpr bool FusedMechanisms = false;

  static constexpr std::size_t IntegralsSize = tensor::I<Cfg>::size();
  static constexpr std::size_t DerivativesSize = kernels::size<tensor::spaceTimePredictor<Cfg>>();
  /// What a cell writes on a face: the trace of its time integral, and the traces of its time
  /// derivatives (see kernels::writeFaceTraces).
  static constexpr std::size_t FaceTraceSize = kernels::size<tensor::faceTrace<Cfg>>();
  static constexpr std::size_t FaceDerivativesSize =
      kernels::familySize<tensor::faceDerivatives<Cfg>>();

  using LocalData = STPLocalData<Cfg>;
  using NeighborData = std::monostate;
};

} // namespace seissol::kernels::solver::stp
#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STP_SOLVER_H_
