// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FACETRACES_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FACETRACES_H_

#include "Alignment.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Common/Typedefs.h"
#include "Core/Kernels/Operands.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"

#include <algorithm>
#include <array>
#include <cstddef>

namespace seissol::unit_test {

/// What a cell of the configuration `Cfg` writes on one of its faces (LTS::FaceTraces), at an
/// address that the kernels can take.
template <typename Cfg>
struct alignas(Alignment) FaceTraceT
    : public std::array<Real<Cfg>, tensor::faceTrace<Cfg>::size()> {};

/// `target` as the operand that the kernels of the faces of a cell of the configuration `Cfg` add
/// to: the field, or the extended field of the solver that keeps the memory variables apart.
template <typename Cfg>
auto liftTarget(Real<Cfg>* target) {
  if constexpr (Cfg::Solver == SolverType::LinearCKAnelastic) {
    return kernels::operand<tensor::Qext>(target);
  } else {
    return kernels::operand<tensor::Q>(target);
  }
}

/// The trace of `timeIntegrated` on `face`, in the cell's own parametrisation of the face, as a
/// cell of the configuration `Cfg` writes it (kernels::writeFaceTraces).
template <typename Cfg>
void writeFaceTrace(const Real<Cfg>* timeIntegrated, std::size_t face, Real<Cfg>* trace) {
  kernel::faceTrace<Cfg> krnl{};
  krnl.bindGlobals(seissol::Pool<Cfg>::host());
  krnl.I = timeIntegrated;
  krnl.faceTrace = trace;
  krnl.execute(face);
}

/// `trace`, which a cell of the configuration `Cfg` wrote on a face in its own parametrisation of
/// the face, in the parametrisation of the neighbor across the face: the reflection of the face
/// applied (init::traceReflection), which the corrector reads a neighbor's trace through and which
/// is its own inverse. So a neighbor whose field on the face is the cell's own writes this there.
template <typename Cfg>
void reflectFaceTrace(const Real<Cfg>* trace, Real<Cfg>* reflected) {
  constexpr std::size_t Quantities = tensor::faceTrace<Cfg>::Shape[multisim::BasisDim<Cfg> + 1];
  // the views of yateto read through a pointer to non-const values
  FaceTraceT<Cfg> copy{};
  std::copy_n(trace, copy.size(), copy.data());
  auto source = init::faceTrace<Cfg>::view::create(copy.data());
  auto target = init::faceTrace<Cfg>::view::create(reflected);
  target.setZero();
  const auto reflection = init::traceReflection<Cfg>::view::create(
      const_cast<Real<Cfg>*>(init::traceReflection<Cfg>::Values));
  // the generator stores the matrices transposed where a configuration fuses simulations
  constexpr bool Transposed = Cfg::NumSimulations > 1;
  reflection.forall([&](const auto* entry, const auto& value) {
    const auto row = Transposed ? entry[1] : entry[0];
    const auto column = Transposed ? entry[0] : entry[1];
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      for (std::size_t quantity = 0; quantity < Quantities; ++quantity) {
        multisim::multisimWrap<Cfg>(target, sim, row, quantity) +=
            value * multisim::multisimWrap<Cfg>(source, sim, column, quantity);
      }
    }
  });
}

/// Adds the corrector of `face` to `target`, as a cell of the configuration `Cfg` applies it
/// (kernels::applyFaceCorrectors): from `ownTrace`, the trace the cell wrote there, and
/// `neighborTrace`, the one the neighbor wrote there, each in its cell's own parametrisation of
/// the face.
template <typename Cfg, typename LocalIntegrationT>
void applyFaceCorrector(const Real<Cfg>* ownTrace,
                        const Real<Cfg>* neighborTrace,
                        const LocalIntegrationT& local,
                        std::size_t face,
                        Real<Cfg>* target) {
  kernel::faceCorrector<Cfg> krnl{};
  krnl.bindGlobals(seissol::Pool<Cfg>::host());
  kernels::bindOperands<Cfg>(krnl,
                             liftTarget<Cfg>(target),
                             kernels::operand<tensor::faceTrace>(ownTrace),
                             kernels::operand<tensor::faceTraceNeighbor>(neighborTrace),
                             kernels::heldBy(local, face));
  krnl.execute(face);
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FACETRACES_H_
