// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_POREPRESSURE_THERMALPRESSURIZATION_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_POREPRESSURE_THERMALPRESSURIZATION_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/TPCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/PorePressure/Dilatancy.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace seissol::dr::friction_law {

/**
 * What a step of the thermal pressurization keeps of the points of a range between its two walks
 * over the wavenumber grid (ThermalPressurization::prepareFluidPressure and finalizeFluidPressure).
 * It belongs to the face that is evaluated, not to the law, which serves all faces of the layer at
 * once.
 */
template <typename Cfg, common::RangeType Type, typename DilatancyT>
struct FluidPressureStep {
  /// the affine law that the step reduces to
  PointValues<Cfg, Type> temperatureOffset{};
  PointValues<Cfg, Type> temperatureSlope{};
  PointValues<Cfg, Type> pressureOffset{};
  PointValues<Cfg, Type> pressureSlope{};

  /// what the pores of the shear zone do meanwhile
  DilatancyT::template StepValues<Type> dilatancy{};

  /// what the second walk needs of the tp::SpectralStep of a wavenumber
  struct Mode {
    PointValues<Cfg, Type> hydraulicDecay;
    PointValues<Cfg, Type> thermalResponse;
    PointValues<Cfg, Type> hydraulicResponse;

    /// the step of a point, without its thermal decay
    [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE tp::SpectralStep<Real<Cfg>>
        at(std::uint32_t pointIndex) const {
      return {.thermalDecay = 0,
              .hydraulicDecay = hydraulicDecay[pointIndex],
              .thermalResponse = thermalResponse[pointIndex],
              .hydraulicResponse = hydraulicResponse[pointIndex]};
    }
  };

  /// The number of wavenumbers whose Mode the first walk leaves for the second one, which computes
  /// the Mode of the others again: on the host those of the default grid
  /// (misc::DefaultTpGridPoints), on the device none, as its threads have no memory of their own
  /// for them.
  static constexpr std::uint32_t KeptModes =
      Type == common::RangeType::CPU ? misc::DefaultTpGridPoints : 0;

  /// the kept modes, and a last one that takes the others, which nothing reads
  std::array<Mode, KeptModes + 1> modes{};
};

/**
 * The shear heating of the fault raises the temperature and the pressure of the pore fluid; we
 * follow Noda & Lapusta (2010), doi:10.1029/2010JB007780. With the distance \f$y\f$ from the fault,
 * the changes of the temperature \f$T\f$ and of the pressure \f$p\f$ obey
 * \f[ \begin{aligned}
 * \frac{\partial T}{\partial t} &= \alpha_{th} \frac{\partial^2 T}{\partial y^2}
 *   + \frac{\tau V}{\rho c} \frac{\exp(-y^2 / (2 w^2))}{\sqrt{2 \pi} w},\\
 * \frac{\partial p}{\partial t} &= \alpha_{hy} \frac{\partial^2 p}{\partial y^2}
 *   + \Lambda \frac{\partial T}{\partial t}.
 * \end{aligned} \f]
 * Their Fourier transforms \f$\Theta, \Pi\f$ are kept on a grid of wavenumbers
 * \f$l = \hat{l} / w\f$ with \f$\hat{l} \in [0, 10]\f$ (see their paragraph [15]). There, the
 * diffusion decays with the rates \f$l^2 \alpha_{th}\f$ and \f$l^2 \alpha_{hy}\f$, the heating is
 * \f$\tau V \exp(-\hat{l}^2 / 2) / (\sqrt{2 \pi} \rho c)\f$, and a step is exact
 * (tp::SpectralStep). The temperature and the pressure on the fault are the inverse transform at
 * \f$y = 0\f$.
 *
 * Noda & Lapusta decouple the two equations by \f$\Sigma = \Pi + \Lambda^\prime \Theta\f$ with
 * \f$\Lambda^\prime = \Lambda \alpha_{th} / (\alpha_{hy} - \alpha_{th})\f$. That is not a number
 * for equal diffusivities, and the pressure \f$\Pi = \Sigma - \Lambda^\prime \Theta\f$ loses digits
 * for similar ones, more with each step; hence, the state here is \f$\Pi\f$ itself.
 *
 * With SegallRiceDilatancy for `DilatancyT`, the slip also opens pores in the shear zone, spread
 * over it as the heat is. The equation of the pressure then has the further term
 * \f$-\frac{1}{\beta} \frac{\partial \phi}{\partial t} \exp(-y^2 / (2 w^2))\f$ on its right side,
 * with the porosity \f$\phi\f$ in the middle of the shear zone.
 *
 * Once for the host and the device: the wavenumber grid and the coefficients on it come with the
 * arguments of the step (FrictionLawArgs::tpGridPoints, ...). The loop over the points of the range
 * lies inside of the one over the grid, so that the host evaluates the points of a face together,
 * in vectors.
 */
template <typename Cfg, typename DilatancyT = NoDilatancy<Cfg>>
class ThermalPressurization {
  public:
  using real = Real<Cfg>;

  static constexpr bool Active = true;
  static constexpr bool Dilates = DilatancyT::Active;
  static constexpr bool HasTemperature = true;

  template <common::RangeType Type>
  using StepCoefficients = FluidPressureStep<Cfg, Type, DilatancyT>;

  /// Points `data` at the variables of the layer that the thermal pressurization has.
  static void copyStorageToLocal(FrictionLawData<Cfg>* data,
                                 DynamicRupture::Layer& layerData,
                                 seissol::initializer::AllocationPlace place) {
    data->temperature = layerData.var<LTSThermalPressurization::Temperature>(Cfg(), place);
    data->pressure = layerData.var<LTSThermalPressurization::Pressure>(Cfg(), place);
    data->theta = layerData.var<LTSThermalPressurization::Theta>(Cfg(), place);
    data->pressureSpectrum =
        layerData.var<LTSThermalPressurization::PressureSpectrum>(Cfg(), place);
    data->halfWidthShearZone =
        layerData.var<LTSThermalPressurization::HalfWidthShearZone>(Cfg(), place);
    data->hydraulicDiffusivity =
        layerData.var<LTSThermalPressurization::HydraulicDiffusivity>(Cfg(), place);
    DilatancyT::copyStorageToLocal(data, layerData, place);
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static real getFluidPressure(const FrictionLawContext<Cfg, Type>& ctx,
                                                  std::uint32_t pointIndex) {
    return ctx.data->pressure[ctx.ltsFace][pointIndex];
  }

  /// the temperature of the shear zone (K)
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static real getTemperature(const FrictionLawContext<Cfg, Type>& ctx,
                                                std::uint32_t pointIndex) {
    return ctx.data->temperature[ctx.ltsFace][pointIndex];
  }

  /**
   * Walk the wavenumber grid once and reduce the step to two coefficients per point.
   *
   * Everything the grid contributes is either carried over from the stored spectral state or
   * generated by this step's shear heating, and the generation is linear in tau * V. The step is
   * therefore an affine function of that one scalar,
   *   p(tau V) = pressureOffset + pressureSlope * tau V,
   * and the same for the temperature. Whatever slip rate the solve settles on, the pressure
   * follows from these coefficients without touching the grid again. The pores that open add to it
   * in proportion to the change of the porosity, which is the same at all wavenumbers.
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void prepareFluidPressure(FrictionLawContext<Cfg, Type>& ctx,
                                                      std::uint32_t timeIndex,
                                                      StepCoefficients<Type>& step) {
    const auto& drParameters = ctx.data->drParameters;
    const GridLoop<Type> grid(ctx, timeIndex);
    if constexpr (DilatancyT::Active) {
      DilatancyT::prepare(ctx, timeIndex, step.dilatancy);
    }

    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> temperatureDiffusion{};
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> temperatureSlope{};
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> pressureDiffusion{};
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> pressureSlope{};

    constexpr std::uint32_t KeptModes = StepCoefficients<Type>::KeptModes;
    for (std::uint32_t gridIndex = 0; gridIndex < grid.count; ++gridIndex) {
      const auto wavenumber = grid.at(gridIndex);
      auto& keptMode = step.modes[std::min(gridIndex, KeptModes)];

      forEachPoint(ctx, [&](std::uint32_t pointIndex) {
        const real thermalRate = grid.thermalRate[pointIndex] * wavenumber.squared;
        const auto mode = grid.spectralStep(wavenumber, pointIndex);

        const real scaledInverseFourierCoefficient =
            wavenumber.inverseFourierCoefficient * grid.inverseHalfWidth[pointIndex];

        // What the spectral state leaves without this step's shear heating: the temperature sets
        // out at the rate -a Theta.
        const real theta = wavenumber.theta[pointIndex];
        const real pressure = wavenumber.pressureSpectrum[pointIndex];
        temperatureDiffusion[pointIndex] +=
            scaledInverseFourierCoefficient * (theta + theta * mode.thermalDecay);
        pressureDiffusion[pointIndex] +=
            scaledInverseFourierCoefficient *
            (pressure + pressure * mode.hydraulicDecay -
             grid.undrainedTPResponse * thermalRate * theta * mode.hydraulicResponse);

        // The heating adds to that rate, and is linear in tau * V, so the whole dependence of the
        // step on the slip rate sits in one scalar and the grid does not have to be walked again.
        const real heating = scaledInverseFourierCoefficient * wavenumber.heatSource;
        temperatureSlope[pointIndex] += heating * mode.thermalResponse;
        pressureSlope[pointIndex] += heating * mode.hydraulicResponse;
        if constexpr (DilatancyT::Active) {
          step.dilatancy.retained[pointIndex] += wavenumber.inverseFourierCoefficient *
                                                 wavenumber.poreSource() *
                                                 grid.retained(wavenumber, mode, pointIndex);
        }

        keptMode.hydraulicDecay[pointIndex] = mode.hydraulicDecay;
        keptMode.thermalResponse[pointIndex] = mode.thermalResponse;
        keptMode.hydraulicResponse[pointIndex] = mode.hydraulicResponse;
      });
    }

    // The state holds the pressure of the fluid, positive in compression; the fluid pressure of
    // the solver has the sign of the stresses.
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      step.temperatureOffset[pointIndex] =
          temperatureDiffusion[pointIndex] + drParameters.initialTemperature;
      step.temperatureSlope[pointIndex] = temperatureSlope[pointIndex] / grid.heatCapacity;
      step.pressureOffset[pointIndex] =
          -pressureDiffusion[pointIndex] + drParameters.initialPressure;
      step.pressureSlope[pointIndex] =
          -(grid.undrainedTPResponse * pressureSlope[pointIndex] / grid.heatCapacity);
    });
  }

  /// the affine law of this step: p(tau V) = offset + slope * tau V; see prepareFluidPressure. The
  /// offset depends on the slip rate `slipRate` (m/s) if this opens pores; it is a number that
  /// carries its derivative, then, if the slip rate is one.
  template <common::RangeType Type, typename S>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static auto fluidPressureOffset(
      const StepCoefficients<Type>& step, std::uint32_t pointIndex, [[maybe_unused]] S slipRate) {
    if constexpr (DilatancyT::Active) {
      return step.pressureOffset[pointIndex] +
             DilatancyT::pressureDrop(step.dilatancy, pointIndex, slipRate);
    } else {
      return step.pressureOffset[pointIndex];
    }
  }
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static real fluidPressureSlope(const StepCoefficients<Type>& step,
                                                    std::uint32_t pointIndex) {
    return step.pressureSlope[pointIndex];
  }

  /// the same law for the temperature (K), at the shear heating `shearHeating` = tau * V, a real or
  /// a number that carries its derivative
  template <common::RangeType Type, typename S>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S
      temperatureAt(const StepCoefficients<Type>& step, std::uint32_t pointIndex, S shearHeating) {
    return step.temperatureOffset[pointIndex] + step.temperatureSlope[pointIndex] * shearHeating;
  }

  /// Evaluate the affine law of the preceding pass at the shear heating tau * V that
  /// `shearHeating(pointIndex)` gives, and at the slip rate `slipRate(pointIndex)` (m/s), but at
  /// the points that `frozen` marks.
  template <common::RangeType Type, typename ShearHeatingT, typename SlipRateT>
  SEISSOL_HOSTDEVICE static void
      updateFluidPressure(FrictionLawContext<Cfg, Type>& ctx,
                          const ShearHeatingT& shearHeating,
                          [[maybe_unused]] const SlipRateT& slipRate,
                          const StepCoefficients<Type>& step,
                          const PointArray<std::int32_t, Cfg, Type>* frozen = nullptr) {
    const auto ltsFace = ctx.ltsFace;
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      // without a branch, see RateAndState::updateStateVariableIterative
      const bool keep = frozen != nullptr && (*frozen)[pointIndex] != 0;
      const real tauV = shearHeating(pointIndex);
      const real temperature = temperatureAt(step, pointIndex, tauV);
      const real pressure = fluidPressureOffset(step, pointIndex, slipRate(pointIndex)) +
                            step.pressureSlope[pointIndex] * tauV;
      const real previousTemperature = ctx.data->temperature[ltsFace][pointIndex];
      const real previousPressure = ctx.data->pressure[ltsFace][pointIndex];
      ctx.data->temperature[ltsFace][pointIndex] = keep ? previousTemperature : temperature;
      ctx.data->pressure[ltsFace][pointIndex] = keep ? previousPressure : pressure;
    });
  }

  /// Advance the spectral state by the shear heating and the slip rate the solve settled on (see
  /// updateFluidPressure), and store it.
  template <common::RangeType Type, typename ShearHeatingT, typename SlipRateT>
  SEISSOL_HOSTDEVICE static void finalizeFluidPressure(FrictionLawContext<Cfg, Type>& ctx,
                                                       const ShearHeatingT& shearHeating,
                                                       const SlipRateT& slipRate,
                                                       std::uint32_t timeIndex,
                                                       const StepCoefficients<Type>& step) {
    const GridLoop<Type> grid(ctx, timeIndex);

    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> heating{};
    // the height of the profile of the pressure that the pores take away, times the half width
    [[maybe_unused]] alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> poreSuction{};
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      heating[pointIndex] = shearHeating(pointIndex) / grid.heatCapacity;
      if constexpr (DilatancyT::Active) {
        poreSuction[pointIndex] =
            DilatancyT::undrainedPressureDrop(step.dilatancy, pointIndex, slipRate(pointIndex)) /
            grid.inverseHalfWidth[pointIndex];
      }
    });

    // what the first walk has kept, and the other wavenumbers
    constexpr std::uint32_t KeptModes = StepCoefficients<Type>::KeptModes;
    const std::uint32_t keptModes = std::min(grid.count, KeptModes);
    for (std::uint32_t gridIndex = 0; gridIndex < keptModes; ++gridIndex) {
      const auto wavenumber = grid.at(gridIndex);
      const auto& mode = step.modes[gridIndex];
      forEachPoint(ctx, [&](std::uint32_t pointIndex) {
        grid.advance(wavenumber,
                     mode.at(pointIndex),
                     heating[pointIndex],
                     poreSuction[pointIndex],
                     pointIndex);
      });
    }
    for (std::uint32_t gridIndex = keptModes; gridIndex < grid.count; ++gridIndex) {
      const auto wavenumber = grid.at(gridIndex);
      forEachPoint(ctx, [&](std::uint32_t pointIndex) {
        const auto mode = grid.spectralStep(wavenumber, pointIndex);
        grid.advance(wavenumber, mode, heating[pointIndex], poreSuction[pointIndex], pointIndex);
      });
    }

    // the coefficients of the preceding pass describe this very state, so the output follows from
    // them rather than from a second sum over the grid
    updateFluidPressure(ctx, shearHeating, slipRate, step);
    if constexpr (DilatancyT::Active) {
      DilatancyT::store(ctx, slipRate, step.dilatancy);
    }
  }

  private:
  /**
   * What the walk over the wavenumber grid of a face reads, taken from the context once before the
   * walk, and the values of the points that do not depend on the wavenumber.
   */
  template <common::RangeType Type>
  struct GridLoop {
    std::uint32_t count;
    real deltaT;
    real heatCapacity;
    real undrainedTPResponse;
    const real* __restrict gridPoints;
    const real* __restrict inverseFourierCoefficients;
    const real* __restrict heatSource;
    /// the spectral state of the face, by the wavenumber and the point
    real (*__restrict theta)[misc::NumPaddedPoints<Cfg>];
    real (*__restrict pressureSpectrum)[misc::NumPaddedPoints<Cfg>];

    /// 1 / w
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> inverseHalfWidth{};
    /// alpha_th / w^2 and alpha_hy / w^2: times the square of a wavenumber of the grid, the rates
    /// at which it decays
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> thermalRate{};
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> hydraulicRate{};

    /// what the points of the face have in common at a wavenumber, and their spectral state there
    struct Wavenumber {
      real squared;
      real inverseFourierCoefficient;
      /// \f$ \exp(-\hat{l}^2 / 2) / \sqrt{2 \pi} \f$
      real heatSource;
      real* __restrict theta;
      real* __restrict pressureSpectrum;

      /// \f$ \exp(-\hat{l}^2 / 2) \f$, the transform of the profile \f$\exp(-y^2 / (2 w^2))\f$ of
      /// the pores, over the half width
      [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE real poreSource() const {
        // sqrt(2 pi)
        constexpr auto Scale = static_cast<real>(std::numbers::sqrt2 / std::numbers::inv_sqrtpi);
        return Scale * heatSource;
      }
    };

    SEISSOL_HOSTDEVICE GridLoop(const FrictionLawContext<Cfg, Type>& ctx, std::uint32_t timeIndex)
        : count(ctx.data->drParameters.tpGridPoints), deltaT(ctx.args->deltaT[timeIndex]),
          heatCapacity(ctx.data->drParameters.heatCapacity),
          undrainedTPResponse(ctx.data->drParameters.undrainedTPResponse),
          gridPoints(ctx.args->tpGridPoints),
          inverseFourierCoefficients(ctx.args->tpInverseFourierCoefficients),
          heatSource(ctx.args->heatSource), theta(&ctx.data->theta[ctx.ltsFace * count]),
          pressureSpectrum(&ctx.data->pressureSpectrum[ctx.ltsFace * count]) {
      const real thermalDiffusivity = ctx.data->drParameters.thermalDiffusivity;
      const auto* __restrict hydraulicDiffusivity = ctx.data->hydraulicDiffusivity[ctx.ltsFace];
      const auto* __restrict halfWidthShearZone = ctx.data->halfWidthShearZone[ctx.ltsFace];
      forEachPoint(ctx, [&](std::uint32_t pointIndex) {
        const real inverse = static_cast<real>(1.0) / halfWidthShearZone[pointIndex];
        inverseHalfWidth[pointIndex] = inverse;
        thermalRate[pointIndex] = thermalDiffusivity * inverse * inverse;
        hydraulicRate[pointIndex] = hydraulicDiffusivity[pointIndex] * inverse * inverse;
      });
    }

    [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE Wavenumber
        at(std::uint32_t gridIndex) const {
      return {.squared = misc::power<2>(gridPoints[gridIndex]),
              .inverseFourierCoefficient = inverseFourierCoefficients[gridIndex],
              .heatSource = heatSource[gridIndex],
              .theta = theta[gridIndex],
              .pressureSpectrum = pressureSpectrum[gridIndex]};
    }

    [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE tp::SpectralStep<real>
        spectralStep(const Wavenumber& wavenumber, std::uint32_t pointIndex) const {
      return tp::spectralStep(thermalRate[pointIndex] * wavenumber.squared,
                              hydraulicRate[pointIndex] * wavenumber.squared,
                              deltaT);
    }

    /// The share of a change of the pressure at the wavenumber that is left when the step `mode`
    /// ends, if it comes at a constant rate over the step.
    [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE real
        retained(const Wavenumber& wavenumber,
                 const tp::SpectralStep<real>& mode,
                 std::uint32_t pointIndex) const {
      return tp::meanDecay(hydraulicRate[pointIndex] * wavenumber.squared * deltaT,
                           mode.hydraulicDecay);
    }

    /// Advances the spectral state of a point by the step `mode` with the heating `heating`
    /// (tau V / (rho c)), and with the pressure `poreSuction` that the opening of the pores takes
    /// away in the middle of the shear zone if no fluid flows, times the half width.
    SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE void advance(const Wavenumber& wavenumber,
                                                          const tp::SpectralStep<real>& mode,
                                                          real heating,
                                                          [[maybe_unused]] real poreSuction,
                                                          std::uint32_t pointIndex) const {
      // Both transforms advance by increments that vanish at the steady state, in which the
      // temperature loses what the heating brings: a mode that has got there stays there in any
      // precision, rather than drifting by the mismatch of exp and expm1 in every step.
      const real theta = wavenumber.theta[pointIndex];
      const real pressure = wavenumber.pressureSpectrum[pointIndex];
      const real temperatureRate =
          heating * wavenumber.heatSource - thermalRate[pointIndex] * wavenumber.squared * theta;
      wavenumber.theta[pointIndex] = theta + temperatureRate * mode.thermalResponse;
      wavenumber.pressureSpectrum[pointIndex] =
          pressure + (pressure * mode.hydraulicDecay +
                      undrainedTPResponse * temperatureRate * mode.hydraulicResponse);
      if constexpr (DilatancyT::Active) {
        wavenumber.pressureSpectrum[pointIndex] -=
            poreSuction * wavenumber.poreSource() * retained(wavenumber, mode, pointIndex);
      }
    }
  };
};

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_POREPRESSURE_THERMALPRESSURIZATION_H_
