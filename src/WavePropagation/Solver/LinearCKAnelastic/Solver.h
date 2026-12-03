// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_SOLVER_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_SOLVER_H_

#include "Core/Common/BasicTypedefs.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"

#include <cstddef>
#include <yateto/InitTools.h>

namespace seissol::numerical {
template <typename>
class MonomialBasis;
} // namespace seissol::numerical

namespace seissol::kernels::solver::linearckanelastic {

class Spacetime;
class Time;
class Local;
class Neighbor;

struct AnelasticLocalData;
struct AnelasticNeighborData;

struct Solver {
  using SpacetimeKernelT = Spacetime;
  using TimeKernelT = Time;
  using LocalKernelT = Local;
  using NeighborKernelT = Neighbor;

  template <typename RealT>
  using TimeBasis = seissol::numerical::MonomialBasis<RealT>;

  /// Every face type. Where the flux reads the material at the points of a face, the map a
  /// condition folds into the flux matrix of the face is applied apart (appliesFoldApart).
  static constexpr FaceTypeSupport implementsFaceType(FaceType /*faceType*/) {
    return faceTypeSupported();
  }

  static constexpr std::size_t IntegralsSize = tensor::I::size();
  static constexpr std::size_t DerivativesSize = yateto::computeFamilySize<tensor::dQ>();
  /// What a cell writes on a face: the trace of its time integral, and the traces of its time
  /// derivatives.
  static constexpr std::size_t FaceTraceSize = tensor::faceTrace::size();
  static constexpr std::size_t FaceDerivativesSize =
      yateto::computeFamilySize<tensor::faceDerivatives>();

  using LocalData = AnelasticLocalData;
  using NeighborData = AnelasticNeighborData;
};

} // namespace seissol::kernels::solver::linearckanelastic
#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_SOLVER_H_
