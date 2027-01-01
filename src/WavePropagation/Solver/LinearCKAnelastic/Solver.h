// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_SOLVER_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_SOLVER_H_

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Numerical/TimeBasis.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/TimeCoefficients.h"

#include <cstddef>
#include <yateto/InitTools.h>

namespace seissol::kernels::solver::linearckanelastic {

template <typename Cfg>
class Spacetime;
template <typename Cfg>
class Time;
template <typename Cfg>
class Local;
template <typename Cfg>
class Neighbor;

template <typename Cfg>
struct AnelasticLocalData;
template <typename Cfg>
struct AnelasticNeighborData;

/// The solver as a configuration `Cfg` runs it, with the kernels of `Cfg`.
template <typename Cfg>
struct Solver {
  using SpacetimeKernelT = Spacetime<Cfg>;
  using TimeKernelT = Time<Cfg>;
  using LocalKernelT = Local<Cfg>;
  using NeighborKernelT = Neighbor<Cfg>;

  /// The time basis the cells expand their state in (the monomial basis of the Cauchy-Kovalevskaya
  /// kernels), and the coefficients its operations take (see StateTimeBasis).
  using TimeBasis = StateTimeBasis<seissol::numerical::MonomialBasis<Real<Cfg>>,
                                   Real<Cfg>,
                                   Cfg::ConvergenceOrder>;

  /// Every face type. Where the flux reads the material at the points of a face, the map a
  /// condition folds into the flux matrix of the face is applied apart (appliesFoldApart).
  static constexpr FaceTypeSupport implementsFaceType(FaceType /*faceType*/) {
    return faceTypeSupported();
  }

  /// The memory variables keep the mechanism in a tensor dimension of their own, apart from the
  /// quantity axis.
  static constexpr bool FusedMechanisms = false;

  static constexpr std::size_t IntegralsSize = tensor::I<Cfg>::size();
  static constexpr std::size_t DerivativesSize = yateto::computeFamilySize<tensor::dQ<Cfg>>();
  /// What a cell writes on a face: the trace of its time integral, and the traces of its time
  /// derivatives (see kernels::writeFaceTraces).
  static constexpr std::size_t FaceTraceSize = kernels::size<tensor::faceTrace<Cfg>>();
  static constexpr std::size_t FaceDerivativesSize =
      yateto::computeFamilySize<tensor::faceDerivatives<Cfg>>();

  using LocalData = AnelasticLocalData<Cfg>;
  using NeighborData = AnelasticNeighborData<Cfg>;
};

} // namespace seissol::kernels::solver::linearckanelastic
#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_SOLVER_H_
