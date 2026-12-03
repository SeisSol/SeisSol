// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FACETRACES_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FACETRACES_H_

#include "Core/Common/Real.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/FaceTraces.h"

#include <array>
#include <cstddef>
#include <type_traits>
#include <utility>

namespace seissol::unit_test {

/// What a cell of the configuration `Cfg` writes on one of its faces (LTS::FaceTraces).
template <typename Cfg>
using FaceTraceT = std::array<Real<Cfg>, tensor::faceTrace<Cfg>::size()>;

namespace facecorrector {
/// Whether a kernel lifts into the extended field of a solver that keeps the memory variables
/// apart, rather than into the field.
template <typename KernelT, typename = void>
struct LiftsIntoExtended : std::false_type {};

template <typename KernelT>
struct LiftsIntoExtended<KernelT, std::void_t<decltype(std::declval<KernelT>().Qext)>>
    : std::true_type {};
} // namespace facecorrector

/// Hands a kernel what its faces lift into: the field, or the extended field.
template <typename KernelT, typename RealT>
void bindLiftTarget(KernelT& krnl, RealT* target) {
  if constexpr (facecorrector::LiftsIntoExtended<KernelT>::value) {
    krnl.Qext = target;
  } else {
    krnl.Q = target;
  }
}

/// The trace of `timeIntegrated` on `face`, in the parametrisation of side `side` of the face, as
/// a cell of the configuration `Cfg` writes it (kernels::writeFaceTraces).
template <typename Cfg>
void writeFaceTrace(const Real<Cfg>* timeIntegrated,
                    std::size_t face,
                    std::size_t side,
                    Real<Cfg>* trace) {
  kernel::faceTrace<Cfg> krnl{};
  krnl.bindGlobals(seissol::Pool<Cfg>::host());
  krnl.I = timeIntegrated;
  krnl.faceTrace = trace;
  krnl.execute(face, side);
}

/// Adds the corrector of `face` to `target`, as a cell of the configuration `Cfg` applies it
/// (kernels::applyFaceCorrectors): from `ownTrace`, the trace the cell wrote there, and
/// `neighborTrace`, the one the neighbor wrote there, both in the parametrisation of side `side`
/// of the face.
template <typename Cfg, typename LocalIntegrationT>
void applyFaceCorrector(const Real<Cfg>* ownTrace,
                        const Real<Cfg>* neighborTrace,
                        const LocalIntegrationT& local,
                        std::size_t face,
                        std::size_t side,
                        Real<Cfg>* target) {
  kernel::faceCorrector<Cfg> krnl{};
  krnl.bindGlobals(seissol::Pool<Cfg>::host());
  bindLiftTarget(krnl, target);
  krnl.faceTrace = ownTrace;
  krnl.faceTraceNeighbor = neighborTrace;
  kernels::bindCorrectorOperands(krnl, local, face);
  krnl.execute(face, side);
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FACETRACES_H_
