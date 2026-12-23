// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_DYNAMICRUPTURE_FRICTIONLAWS_TPCOMMON_H_
#define SEISSOL_SRC_DYNAMICRUPTURE_FRICTIONLAWS_TPCOMMON_H_

#include "DynamicRupture/Misc.h"
#include "Initializer/Parameters/DRParameters.h"
#include "Kernels/Precision.h"
#include "Memory/Descriptor/DynamicRupture.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

namespace seissol::dr::friction_law::tp {

/**
 * Logarithmic gridpoints as defined in Noda&Lapusta (14). These are the \f$\hat{l}\f$ for
 * ThermalPressurization.
 */
template <size_t N, typename RealT = real>
class GridPoints {
  public:
  GridPoints() {
    for (size_t i = 0; i < N; ++i) {
      values_[i] =
          misc::TpMaxWaveNumber * std::exp(-misc::TpLogDz * (misc::NumTpGridPoints - i - 1));
    }
  }

#pragma omp declare simd
  const RealT& operator[](size_t i) const { return values_[i]; };
  [[nodiscard]] const std::array<RealT, N>& data() const { return values_; }

  private:
  std::array<RealT, N> values_;
};

/**
 * Inverse Fourier coefficients on the logarithmic grid.
 */
template <size_t N, typename RealT = real>
class InverseFourierCoefficients {
  public:
  constexpr InverseFourierCoefficients() {
    const GridPoints<N, double> localGridPoints;

    for (size_t i = 1; i < N - 1; ++i) {
      values_[i] = std::sqrt(2 / M_PI) * localGridPoints[i] * misc::TpLogDz;
    }
    values_[0] = std::sqrt(2 / M_PI) * localGridPoints[0] * (1 + misc::TpLogDz);
    values_[N - 1] = std::sqrt(2 / M_PI) * localGridPoints[N - 1] * 0.5 * misc::TpLogDz;
  }

#pragma omp declare simd
  const RealT& operator[](size_t i) const { return values_[i]; };
  [[nodiscard]] const std::array<RealT, N>& data() const { return values_; }

  private:
  std::array<RealT, N> values_;
};

/**
 * Stores the heat generation (without tauV) \f$\exp\left(\hat{l}^2/2\right) / \sqrt{2 \pi}\f$.
 */
template <size_t N, typename RealT = real>
class GaussianHeatSource {
  public:
  constexpr GaussianHeatSource() {
    const GridPoints<N, double> localGridPoints;
    const double factor = 1 / std::sqrt(2.0 * M_PI);

    for (size_t i = 0; i < N; ++i) {
      const double heatGeneration = std::exp(-0.5 * misc::power<2>(localGridPoints[i]));
      values_[i] = factor * heatGeneration;
    }
  }

#pragma omp declare simd
  const RealT& operator[](size_t i) const { return values_[i]; };
  [[nodiscard]] const std::array<RealT, N>& data() const { return values_; }

  private:
  std::array<RealT, N> values_;
};

/**
 * How far the hydraulic diffusivity has to lie from the thermal one, relative to it.
 *
 * ThermalPressurization takes the pore pressure out of
 * \f$\Sigma = \Pi + \Lambda^\prime \Theta\f$, where
 * \f$\Lambda^\prime = \Lambda \alpha_{th} / (\alpha_{hy} - \alpha_{th})\f$. The closer the two
 * diffusivities, the more digits of the pressure cancel, and if they are equal, it is not a number.
 * The rounding errors add up over the updates of the state, of which each time step has one per
 * point of the time quadrature: at this distance, in tests with random parameters, the error of the
 * pressure reached 0.3 per cent after 20,000 updates, and 16 per cent after a million.
 */
template <typename RealT>
constexpr RealT MinDiffusivityDistance = 1000000 * std::numeric_limits<RealT>::epsilon();

/// Whether the two diffusivities lie far enough apart; see MinDiffusivityDistance.
template <typename RealT>
bool diffusivitiesDiffer(RealT hydraulic, RealT thermal) {
  return std::abs(hydraulic - thermal) > MinDiffusivityDistance<RealT> * thermal;
}

} // namespace seissol::dr::friction_law::tp

#endif // SEISSOL_SRC_DYNAMICRUPTURE_FRICTIONLAWS_TPCOMMON_H_
