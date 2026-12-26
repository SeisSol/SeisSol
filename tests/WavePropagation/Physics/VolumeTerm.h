// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_VOLUMETERM_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_VOLUMETERM_H_

#include "Alignment.h"
#include "Core/Common/Real.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/StarOperands.h"

#include <array>
#include <cstddef>
#include <type_traits>
#include <utility>
#include <yateto.h>

namespace seissol::unit_test {

/// The size of the cells of the checks that form a volume term, in m. In a cell of rock of one
/// meter, the last time derivatives of order 8 are beyond the range of single precision. What an
/// operator of a cell adds goes with the inverse of its size.
constexpr double CellSize = 100.0;

namespace volumeterm {
/// Whether a kernel takes the volume term the predictor of a cell forms for its corrector
/// (LocalTmp::volumeFused): the predictor writes it, the corrector reads it.
template <typename KernelT, typename = void>
struct TakesVolumeFused : std::false_type {};

template <typename KernelT>
struct TakesVolumeFused<KernelT, std::void_t<decltype(std::declval<KernelT>().volumeFused)>>
    : std::true_type {};

/// Whether a kernel reads the source term as the one matrix a cell carries in the data of its
/// solver (model::initializeSpecificLocalData), rather than at the sample points of its material.
template <typename KernelT, typename = void>
struct ReadsCellSource : std::false_type {};

template <typename KernelT>
struct ReadsCellSource<KernelT, std::void_t<decltype(std::declval<KernelT>().ET)>>
    : std::true_type {};

/// Whether the volume term of any time integral of the configuration `Cfg` can be formed the way
/// a cell forms it: by the volume kernel, or by the derivative chain run on that time integral as
/// the field (see addVolumeTerm). A predictor that solves for its space-time field hands on the
/// volume term of that field alone.
template <typename Cfg, typename VolumeT>
constexpr bool FormsVolumeTermOf =
    !TakesVolumeFused<VolumeT>::value || TakesVolumeFused<kernel::derivative<Cfg>>::value;
} // namespace volumeterm

/// Hands a predictor or a corrector the buffer the volume term goes through, where the build
/// forms the volume term in the predictor.
template <typename Cfg, typename KernelT>
void bindVolumeFused(KernelT& krnl, kernels::LocalTmp<Cfg>& tmp) {
  if constexpr (volumeterm::TakesVolumeFused<KernelT>::value) {
    krnl.volumeFused = tmp.volumeFused;
  }
}

/// Hands a kernel the source term of the cell in whichever shape the cell carries it, as the host
/// does: the one matrix of the cell, or the scalars at the sample points of its material.
template <typename KernelT, typename LocalIntegrationT>
void bindSourceTerm(KernelT& krnl, const LocalIntegrationT& local) {
  if constexpr (volumeterm::ReadsCellSource<KernelT>::value) {
    krnl.ET = local.specific.sourceMatrix;
  }
  kernels::bindSourceOperands(krnl, local);
}

/// Adds the volume term of the corrector of the configuration `Cfg` for the time integral
/// `timeIntegrated` to `update`, with the operator `local` carries, the way a cell forms it.
///
/// Where the build forms the volume term in the predictor, the predictor runs first, with the
/// first Taylor weight one and the others zero: its time integral is then the field it starts
/// from, so the volume term it hands on is the one of `timeIntegrated`.
template <typename Cfg, typename VolumeT, typename LocalIntegrationT>
void addVolumeTerm(Real<Cfg>* timeIntegrated, Real<Cfg>* update, const LocalIntegrationT& local) {
  using real = Real<Cfg>;
  static_assert(volumeterm::FormsVolumeTermOf<Cfg, VolumeT>,
                "the predictor of this build forms the volume term of its own field alone");
  constexpr bool FromPredictor = volumeterm::TakesVolumeFused<VolumeT>::value;

  VolumeT volume{};
  volume.bindGlobals(seissol::Pool<Cfg>::host());
  volume.Q = update;
  kernels::LocalTmp<Cfg> tmp(0.0);
  if constexpr (FromPredictor) {
    using DerivativeT = kernel::derivative<Cfg>;
    alignas(Alignment) std::array<real, yateto::computeFamilySize<tensor::dQ<Cfg>>()> derivatives{};
    alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> integrated{};

    DerivativeT derivative{};
    derivative.bindGlobals(seissol::Pool<Cfg>::host());
    kernels::bindStarOperands<Cfg>(derivative, local);
    bindSourceTerm(derivative, local);
    derivative.dQ(0) = timeIntegrated;
    for (std::size_t i = 1; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
      derivative.dQ(i) = derivatives.data() + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
    }
    derivative.I = integrated.data();
    for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
      derivative.power(i) = i == 0 ? 1 : 0;
    }
    bindVolumeFused(derivative, tmp);
    // the member that writes the derivatives out
    derivative.execute(0);
  } else {
    volume.I = timeIntegrated;
    kernels::bindStarOperands<Cfg>(volume, local);
    bindSourceTerm(volume, local);
  }
  bindVolumeFused(volume, tmp);
  volume.execute();
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_VOLUMETERM_H_
