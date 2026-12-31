// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_INTEGRALEXCHANGE_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_INTEGRALEXCHANGE_H_

#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"

#include <cstddef>
#include <limits>
#include <optional>
#include <vector>

namespace seissol::recording {

/// More cells than any layer has: for CorrectionForm::leastIntegralReaders, no cell reads the time
/// integrals of its neighbors.
constexpr std::size_t NeverReadIntegrals = std::numeric_limits<std::size_t>::max();

/// How the steps of the cells run on a device, where a run has a choice. The results are the same
/// up to rounding.
struct CorrectionForm {
  /// Whether one kernel corrects some of the cells and predicts their next step (see JoinedStep).
  bool joinsSteps{false};
  /// The correctors of a cell can take the traces from the time integrals of the cell and of its
  /// neighbors (see IntegralExchange): from how many such cells of a layer on they do so. No value
  /// stands for what is best on the device. The layers must not share the memory of their integrals
  /// then.
  std::optional<std::size_t> leastIntegralReaders{NeverReadIntegrals};
};

/// CorrectionForm::leastIntegralReaders for the configuration `Cfg`: NeverReadIntegrals where the
/// device has no kernel for it (kernels::ReadsNeighborIntegrals), or where the time integrals of
/// the next step may already be in the place of those to read, with joined steps.
///
/// Without a value, that is so as well unless the kernel is the faster one on the device
/// (PrefersIntegrals). It is then the size from which on a layer has a kernel for the traces alone
/// (kernels::FaceOutputBatches::MostMergedCells): what there is to gain are the traces that nobody
/// reads any more, and the kernel that writes everything else at the faces takes hardly longer with
/// the traces. For so many cells, an NVIDIA B200 corrects a cell from the integrals in about the
/// time that it takes with finished traces.
template <typename Cfg>
std::size_t leastIntegralReaders(const CorrectionForm& form);

/// What the cells of a layer have to do with the time integrals of whole cells that correctors read
/// (IntegralExchange).
struct IntegralsOfLayer {
  /// Which cells take the traces of their faces from such integrals; empty if none does.
  std::vector<bool> readers;
  /// The cells that sum up their integrals over the steps that a neighbor takes at once, in
  /// ascending order.
  std::vector<unsigned> summing;
  /// The cells that leave the integral over each of the steps a neighbor takes within one of
  /// theirs, in ascending order, and how many steps these are.
  std::vector<unsigned> dividing;
  std::size_t substeps{1};

  /// How many integrals the scratch memory of the layer holds if it has `cells` cells: those of all
  /// cells, the sums of the cells `summing`, and for each of the cells `dividing` all of its
  /// `substeps`, in this order.
  [[nodiscard]] std::size_t count(std::size_t cells) const {
    return cells + summing.size() + dividing.size() * substeps;
  }
};

/**
 * Which cells take the traces of their faces from the time integrals of whole cells on a device,
 * and which integrals the cells leave for that.
 *
 * Where a trace is a few of the modes of a cell (kernels::ReadsNeighborIntegrals), the correctors
 * of a cell can find the traces of its faces in the integrals of the cell and of its neighbors, and
 * nobody has to write them. What they read of a neighbor depends on its time step, as the traces do
 * (BufferType): with the same step its time integral, which the predictor writes in any case; with
 * a smaller one the sum of its integrals over the steps that the cell takes at once; and with a
 * larger one its integral over the step of the cell, one for each of these within its own.
 *
 * That is up to the cell: it needs a neighbor of the same configuration on the same rank on each of
 * its faces, but for those of a free surface and those that absorb the waves, where the corrector
 * reads zeros. None of the neighbors may take more than MaxSubsteps of the steps of the cell in one
 * of theirs. And a layer in which only a few cells could read has them all take the traces, as a
 * layer with only a few cells leaves no sums and no integrals over parts of its step
 * (leastIntegralReaders()).
 *
 * All of these integrals are in the scratch memory of the layer whose cells leave them
 * (LTS::IntegratedDofsScratch, see IntegralsOfLayer::count()). They stay there until these cells
 * predict their next step, as the traces do in the buffers of the faces, and as long as the layer
 * shares its scratch memory with no other.
 */
class IntegralExchange {
  public:
  /// No cell reads the integrals of its neighbors.
  IntegralExchange() = default;

  /// Of the cells of `cells`, for a correction of the form `form`. As long as the flux matrices of
  /// the cells are not set up (`fluxesKnown`), it takes all cells for readers that may turn out to
  /// be some then: so it has at least the integrals that there will be.
  IntegralExchange(LTS::Storage& cells, const CorrectionForm& form, bool fluxesKnown);

  /// The integrals of the layer of the color `color`.
  [[nodiscard]] const IntegralsOfLayer& ofLayer(std::size_t color) const;

  /// Whether a cell takes the traces of its faces from the integrals.
  [[nodiscard]] bool reads(const initializer::StoragePosition& cell) const;

  /// Where a neighbor finds the integral of the cell `cell`, of the configuration `Cfg`, on the
  /// device: the one that stands for a trace in a buffer of the type `type`. For
  /// BufferType::SubstepIntegrals, that is the integral over the first of the steps of the
  /// neighbor; those over the other ones follow.
  template <typename Cfg>
  [[nodiscard]] Real<Cfg>* integralOf(const initializer::StoragePosition& cell,
                                      BufferType type) const;

  private:
  /// Which cells of `layer` can read the integrals of their neighbors, if there are enough of them.
  template <typename Cfg>
  std::vector<bool>
      findReaders(LTS::Layer& layer, const CorrectionForm& form, bool fluxesKnown) const;
  /// Has the cells of all layers leave what the readers of `layer` read.
  void addReadersOf(LTS::Layer& layer);

  LTS::Storage* cells_{nullptr};
  // by color; empty if no cell reads anything
  std::vector<IntegralsOfLayer> layers_;
};

} // namespace seissol::recording

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_INTEGRALEXCHANGE_H_
