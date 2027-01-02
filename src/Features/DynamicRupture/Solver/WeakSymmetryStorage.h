// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_WEAKSYMMETRYSTORAGE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_WEAKSYMMETRYSTORAGE_H_

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/TimeStepping/Layout/Halo.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Solver.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <type_traits>

namespace seissol {

/**
 * The cells at the faults that take the symmetry of the stress only weakly (see
 * dr::makeWeakSymmetryStage()), in a storage of their own: with the layers of the storage of the
 * cells (see LTS), and in the order the cells have there. Such a cell has a few stress fields more
 * than the others, which belong to one of its faces, on a fault. Their amplitudes are unknowns like
 * the degrees of freedom. codegen/kernels/weak_symmetry.py says what the fields are, and what the
 * matrices are for.
 */
struct LTSWeakSymmetry {
  using Storage = initializer::Storage;
  using Layer = initializer::Layer;

  /// Whether the cells of the configuration `Cfg` can have the fields: those of a solid without
  /// pores.
  template <typename Cfg>
  static constexpr bool Available = !std::is_void_v<weakSymmetryFields::tensor::amplitude<Cfg>>;

  // (a configuration without the fields has no such tensors, and no cells here)
  template <typename Cfg>
  using AmplitudeArray =
      Real<Cfg>[zeroGuard(kernels::size<weakSymmetryFields::tensor::amplitude<Cfg>>())];
  template <typename Cfg>
  using MisfitArray =
      Real<Cfg>[zeroGuard(kernels::size<weakSymmetryFields::tensor::misfit<Cfg>>())];
  template <typename Cfg>
  using SavedArray = Real<Cfg>[zeroGuard(kernels::size<weakSymmetryFields::tensor::saved<Cfg>>())];

  /// The matrices of a cell: from the components of the fields, in the coordinates of the reference
  /// cell, to the quantities, and back.
  template <typename Cfg>
  struct CellMatrices {
    template <typename TensorT>
    using Matrix = Real<Cfg>[zeroGuard(kernels::size<TensorT>())];

    alignas(Alignment) Matrix<weakSymmetryFields::tensor::stressOfFields<Cfg>> stressOfFields;
    alignas(Alignment) Matrix<weakSymmetryFields::tensor::strainForFields<Cfg>> strainForFields;
    alignas(Alignment) Matrix<weakSymmetryFields::tensor::velocityOfForce<Cfg>> velocityOfForce;
    alignas(Alignment) Matrix<weakSymmetryFields::tensor::velocityForFields<Cfg>> velocityForFields;
    alignas(Alignment) Matrix<weakSymmetryFields::tensor::imposedForFields<Cfg>> imposedForFields;
    alignas(Alignment) Matrix<weakSymmetryFields::tensor::solve<Cfg>> solve;
  };

  /// The cell that has the fields: its number in its layer of the storage of the cells, and the
  /// side of the face that they belong to.
  struct CellSide {
    std::uint32_t cell{};
    std::uint8_t side{};
  };

  /// The place of a cell here among those of its layer, counted from one; zero for a cell without
  /// the fields. In the storage of the cells, on the host only.
  struct Slot : public initializer::Variable<std::uint32_t> {};

  /// See CellSide; on the host only.
  struct Owner : public initializer::Variable<CellSide> {};
  /// The amplitudes of the fields (Pa); they are part of the checkpoints.
  struct Amplitudes : public initializer::VariantVariable<AmplitudeArray> {};
  /// The amplitudes of the ghost cells, for the outputs only, as LTS::DofsHalo.
  struct AmplitudesHalo : public initializer::VariantVariable<AmplitudeArray> {};
  /// What the strain of the cell and the velocities at its face have left in a step so far for the
  /// amplitudes to change by.
  struct Misfits : public initializer::VariantVariable<MisfitArray> {};
  /// The degrees of freedom of the cell before a part of a step.
  struct Saved : public initializer::VariantVariable<SavedArray> {};
  /// See CellMatrices.
  struct Matrices : public initializer::VariantVariable<CellMatrices> {};

  /// The side of a cell whose face has the fields: that of its first face on a fault, as the fields
  /// of two faces would not know of each other. A cell with a free surface under gravity has none:
  /// the displacement of that surface takes the stresses of the predictor before the fields leave
  /// them.
  static std::optional<std::uint8_t> sideOf(const CellLocalInformation& cell);
  /// The same from the types of the faces of the cell.
  static std::optional<std::uint8_t> sideOf(const std::array<FaceType, Cell::NumFaces>& faceTypes);

  /// How many amplitudes a cell of the configuration `Cfg` has.
  template <typename Cfg>
  static constexpr std::size_t amplitudeCount() {
    return kernels::size<weakSymmetryFields::tensor::amplitude<Cfg>>();
  }

  /// How many values a cell of the configuration `Cfg` keeps behind its derivatives for the faces
  /// of the faults, also for those on other ranks: the amplitudes; a multiple of the alignment.
  template <typename Cfg>
  static constexpr std::size_t valuesBehindDerivatives() {
    constexpr std::size_t PerAlignment = Alignment / sizeof(Real<Cfg>);
    return (amplitudeCount<Cfg>() + PerAlignment - 1) / PerAlignment * PerAlignment;
  }

  /// The amplitudes behind the derivatives `derivatives` of a cell (see LTS::Derivatives), those
  /// that the prediction of the derivatives started from; zero for a cell without the fields.
  template <typename Cfg, typename RealT>
  static RealT* amplitudesBehind(RealT* derivatives) {
    static_assert(std::is_same_v<std::remove_const_t<RealT>, Real<Cfg>>);
    return derivatives + kernels::SolverOf<Cfg>::DerivativesSize;
  }

  /// Adds the data to the storage of the cells, `cells`; without the fields, for no layer.
  static void addToCells(LTS::Storage& cells, bool weakSymmetry);

  /// Adds the data to `storage`, and gives it the layers of `cells`, without cells so far.
  static void addTo(Storage& storage, const LTS::Storage& cells);

  /// Lays out the cells of `cells` that have the fields in `storage`, and notes their places in
  /// `cells` (see Slot).
  static void layoutCells(Storage& storage, LTS::Storage& cells);

  /// The cells of `layout`, the layout of `cells`, that have the fields: the regions that the ranks
  /// exchange, each with as many cells as it has in this storage.
  static initializer::MeshLayout exchangedCells(const initializer::MeshLayout& layout,
                                                const LTS::Storage& cells);

  /// The amplitudes of the cell at `position` of `cells` in `storage`, on the host and as the
  /// outputs find them; null for a cell without the fields.
  template <typename Cfg>
  static Real<Cfg>* amplitudesOf(Storage& storage,
                                 const LTS::Storage& cells,
                                 const initializer::StoragePosition& position) {
    const auto slot = cells.lookup<Slot>(position);
    if (slot == 0) {
      return nullptr;
    }
    auto& layer = storage.layer(position.color);
    return layer.getIdentifier().halo == HaloType::Ghost
               ? layer.template var<AmplitudesHalo>(Cfg())[slot - 1]
               : layer.template var<Amplitudes>(Cfg())[slot - 1];
  }

  /// Registers `storage` and the data to checkpoint; a cell is identified by its global id and its
  /// copy, of the `copyCount` copies of the cells.
  static void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                          Storage& storage,
                                          const LTS::Storage& cells,
                                          std::size_t copyCount);
};

} // namespace seissol

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_WEAKSYMMETRYSTORAGE_H_
