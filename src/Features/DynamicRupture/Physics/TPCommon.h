// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_TPCOMMON_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_TPCOMMON_H_

#include "Core/Common/Marker.h"
#include "Core/Numerical/VectorMath.h"
#include "Features/DynamicRupture/Misc.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace seissol::dr::friction_law::tp {

/**
 * Logarithmic gridpoints as defined in Noda&Lapusta (14). These are the \f$\hat{l}\f$ for
 * ThermalPressurization.
 */
template <typename RealT>
class GridPoints {
  public:
  explicit GridPoints(std::size_t count) : values_(count) {
    for (std::size_t i = 0; i < count; ++i) {
      values_[i] = misc::TpMaxWaveNumber * std::exp(-misc::TpLogDz * (count - i - 1));
    }
  }

  const RealT& operator[](std::size_t i) const { return values_[i]; };
  [[nodiscard]] const std::vector<RealT>& data() const { return values_; }
  [[nodiscard]] std::size_t size() const { return values_.size(); }

  private:
  std::vector<RealT> values_;
};

/**
 * Inverse Fourier coefficients on the logarithmic grid.
 */
template <typename RealT>
class InverseFourierCoefficients {
  public:
  explicit InverseFourierCoefficients(std::size_t count) : values_(count) {
    const GridPoints<double> localGridPoints(count);

    for (std::size_t i = 1; i + 1 < count; ++i) {
      values_[i] = std::sqrt(2 / M_PI) * localGridPoints[i] * misc::TpLogDz;
    }
    values_[0] = std::sqrt(2 / M_PI) * localGridPoints[0] * (1 + misc::TpLogDz);
    if (count > 1) {
      values_[count - 1] = std::sqrt(2 / M_PI) * localGridPoints[count - 1] * 0.5 * misc::TpLogDz;
    }
  }

  const RealT& operator[](std::size_t i) const { return values_[i]; };
  [[nodiscard]] const std::vector<RealT>& data() const { return values_; }
  [[nodiscard]] std::size_t size() const { return values_.size(); }

  private:
  std::vector<RealT> values_;
};

/**
 * Stores the heat generation (without tauV) \f$\exp\left(-\hat{l}^2/2\right) / \sqrt{2 \pi}\f$.
 */
template <typename RealT>
class GaussianHeatSource {
  public:
  explicit GaussianHeatSource(std::size_t count) : values_(count) {
    const GridPoints<double> localGridPoints(count);
    const double factor = 1 / std::sqrt(2.0 * M_PI);

    for (std::size_t i = 0; i < count; ++i) {
      const double heatGeneration = std::exp(-0.5 * misc::power<2>(localGridPoints[i]));
      values_[i] = factor * heatGeneration;
    }
  }

  const RealT& operator[](std::size_t i) const { return values_[i]; };
  [[nodiscard]] const std::vector<RealT>& data() const { return values_; }
  [[nodiscard]] std::size_t size() const { return values_.size(); }

  private:
  std::vector<RealT> values_;
};

/**
 * What a step in time does to one wavenumber of the temperature and of the pore pressure.
 *
 * Their Fourier transforms \f$\Theta\f$ and \f$\Pi\f$ follow
 * \f[ \Theta^\prime = -a \Theta + q, \qquad \Pi^\prime = -h \Pi + \Lambda \Theta^\prime, \f]
 * where \f$a\f$ and \f$h\f$ are the rates at which the wavenumber decays by the conduction of heat
 * and by the flow of the fluid, and \f$q\f$ is the heating, constant over the step. The temperature
 * changes at the rate \f$r = q - a \Theta\f$ when the step begins, and after the time
 * \f$\Delta t\f$,
 * \f[ \begin{aligned}
 * \Theta(\Delta t) &= \Theta + r \int_0^{\Delta t} e^{-a s} ds,\\
 * \Pi(\Delta t) &= \Pi e^{-h \Delta t}
 *   + \Lambda r \int_0^{\Delta t} e^{-h (\Delta t - s)} e^{-a s} ds.
 * \end{aligned} \f]
 * This is exact for any two rates, also for equal ones and for zero.
 */
template <typename RealT>
struct SpectralStep {
  /// \f$e^{-a \Delta t} - 1\f$ and \f$e^{-h \Delta t} - 1\f$
  RealT thermalDecay;
  RealT hydraulicDecay;
  /// the two integrals: the change of the temperature and of the pressure per unit of \f$r\f$ (of
  /// \f$\Lambda r\f$)
  RealT thermalResponse;
  RealT hydraulicResponse;
};

/// The mean of \f$e^{-s}\f$ over \f$[0, x]\f$ for \f$x \geq 0\f$, from `decay` =
/// \f$e^{-x} - 1\f$.
template <typename RealT>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE RealT meanDecay(RealT x, RealT decay) {
  return x > 0 ? -decay / x : static_cast<RealT>(1.0);
}

/// The SpectralStep of the width `deltaT` for the rates a (thermal) and h (hydraulic) >= 0.
template <typename RealT>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE SpectralStep<RealT>
    spectralStep(RealT thermalRate, RealT hydraulicRate, RealT deltaT) {
  const RealT thermalDecay = vmath::expm1(-thermalRate * deltaT);
  const RealT hydraulicDecay = vmath::expm1(-hydraulicRate * deltaT);

  // the second integral is (exp(-a dt) - exp(-h dt)) / (h - a); with the slower decay taken out,
  // nothing cancels
  const RealT difference = std::abs(hydraulicRate - thermalRate) * deltaT;
  const RealT slowerDecay = static_cast<RealT>(1.0) + std::max(thermalDecay, hydraulicDecay);
  return {thermalDecay,
          hydraulicDecay,
          deltaT * meanDecay(thermalRate * deltaT, thermalDecay),
          deltaT * slowerDecay * meanDecay(difference, vmath::expm1(-difference))};
}

} // namespace seissol::dr::friction_law::tp

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_TPCOMMON_H_
