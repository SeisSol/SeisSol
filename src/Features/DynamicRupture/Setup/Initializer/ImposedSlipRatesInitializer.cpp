// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ImposedSlipRatesInitializer.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/FaultGeometry.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

namespace seissol::dr::initializer {
void ImposedSlipRatesInitializer::readFault(DynamicRupture::Storage& drStorage) {
  const auto requestLayer = [&](seissol::initializer::FaultParameterDB& faultParameterDB,
                                DynamicRupture::Layer& layer) -> StoreLayer {
    return dispatchConfig(layer.getIdentifier().config, [&](auto cfg) -> StoreLayer {
      using Cfg = decltype(cfg);
      using real = Real<Cfg>;
      // parameters to be read from fault parameters yaml file
      std::unordered_map<std::string, void*> parameterToStorageMap;

      // First read slip in strike/dip direction. Later we will rotate this to the face aligned
      // coordinate system.
      using VectorOfArraysT = std::vector<std::array<real, misc::NumPaddedPoints<Cfg>>>;
      const auto strikeSlip = std::make_shared<VectorOfArraysT>(layer.size());
      const auto dipSlip = std::make_shared<VectorOfArraysT>(layer.size());
      // the first value, which a layer without faces does not have
      const auto firstValue = [](VectorOfArraysT& values) -> real* {
        return values.empty() ? nullptr : values.front().data();
      };
      auto* onsetTime = layer.var<LTSImposedSlipRates::OnsetTime>(Cfg());
      parameterToStorageMap.insert({"strike_slip", firstValue(*strikeSlip)});
      parameterToStorageMap.insert({"dip_slip", firstValue(*dipSlip)});
      parameterToStorageMap.insert({"rupture_onset", reinterpret_cast<real*>(onsetTime)});

      // get additional parameters (for derived friction laws)
      addAdditionalParameters(parameterToStorageMap, layer);

      requestParameters<Cfg>(faultParameterDB, layer, parameterToStorageMap);

      return [&layer, strikeSlip, dipSlip, this] {
        rotateSlipToFaultCS<Cfg>(layer,
                                 *strikeSlip,
                                 *dipSlip,
                                 layer.var<LTSImposedSlipRates::ImposedSlipDirection1>(Cfg()),
                                 layer.var<LTSImposedSlipRates::ImposedSlipDirection2>(Cfg()));

        // Set initial and nucleation stress to zero, these are not needed for this FL
        const auto sourceCount = stressSourceCount(*drParameters_);
        auto* stressInFaultCS = layer.var<DynamicRupture::StressSourceInFaultCS>(Cfg());
        auto* pressure = layer.var<DynamicRupture::StressSourcePressure>(Cfg());
        auto* onset = layer.var<DynamicRupture::StressSourceOnset>(Cfg());
        auto* riseTime = layer.var<DynamicRupture::StressSourceRiseTime>(Cfg());
        for (std::uint32_t source = 0; source < sourceCount; ++source) {
          for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
            for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>;
                 ++pointIndex) {
              for (std::uint32_t dim = 0; dim < 6; ++dim) {
                stressInFaultCS[ltsFace * sourceCount + source][dim][pointIndex] = 0;
              }
              pressure[ltsFace * sourceCount + source][pointIndex] = 0;
              onset[ltsFace * sourceCount + source][pointIndex] = 0;
              riseTime[ltsFace * sourceCount + source][pointIndex] = 0;
            }
          }
        }
      };
    });
  };
  readLayers(drStorage, requestLayer);
}

void ImposedSlipRatesInitializer::deriveInitialState(DynamicRupture::Storage& drStorage) {
  for (auto& layer : drStorage.leaves(Ghost)) {
    fixInterpolatedSTFParameters(layer);
    initializeOtherVariables(layer);
  }
}

template <typename Cfg>
void ImposedSlipRatesInitializer::rotateSlipToFaultCS(
    DynamicRupture::Layer& layer,
    const std::vector<std::array<Real<Cfg>, misc::NumPaddedPoints<Cfg>>>& strikeSlip,
    const std::vector<std::array<Real<Cfg>, misc::NumPaddedPoints<Cfg>>>& dipSlip,
    Real<Cfg> (*imposedSlipDirection1)[misc::NumPaddedPoints<Cfg>],
    Real<Cfg> (*imposedSlipDirection2)[misc::NumPaddedPoints<Cfg>]) {
  for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
    const auto& drFaceInformation = layer.var<DynamicRupture::FaceInformation>();
    const auto meshFace = drFaceInformation[ltsFace].meshFace;
    // the frame of the fault at each of its points, which turns along a curved face
    const auto frames = faultFramesAtPoints<Cfg>(meshFace, faultMesh().mesh);

    for (uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
      const auto& frame = frames[quadraturePointOf<Cfg>(pointIndex).value_or(0)];
      const CoordinateT normal{frame.normal(0), frame.normal(1), frame.normal(2)};
      const CoordinateT tangent1{frame.tangent1(0), frame.tangent1(1), frame.tangent1(2)};
      CoordinateT strikeVector{};
      CoordinateT dipVector{};
      misc::computeStrikeAndDipVectors(normal, strikeVector, dipVector);

      // cos^2 can be greater than 1 because of rounding errors
      const double cos = std::clamp(MeshTools::dot(strikeVector, tangent1), -1.0, 1.0);
      CoordinateT crossProduct{};
      MeshTools::cross(strikeVector, tangent1, crossProduct);
      const double scalarProduct = MeshTools::dot(crossProduct, normal);
      const double sin = std::sqrt(1 - cos * cos) * std::copysign(1.0, scalarProduct);
      imposedSlipDirection1[ltsFace][pointIndex] =
          cos * strikeSlip[ltsFace][pointIndex] + sin * dipSlip[ltsFace][pointIndex];
      imposedSlipDirection2[ltsFace][pointIndex] =
          -sin * strikeSlip[ltsFace][pointIndex] + cos * dipSlip[ltsFace][pointIndex];
    }
  }
}

void ImposedSlipRatesInitializer::fixInterpolatedSTFParameters(DynamicRupture::Layer& layer) {
  // do nothing
}

void ImposedSlipRatesYoffeInitializer::addAdditionalParameters(
    std::unordered_map<std::string, void*>& parameterToStorageMap, DynamicRupture::Layer& layer) {
  dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
    using Cfg = decltype(cfg);
    using real = Real<Cfg>;
    real(*tauS)[misc::NumPaddedPoints<Cfg>] = layer.var<LTSImposedSlipRatesYoffe::TauS>(Cfg());
    real(*tauR)[misc::NumPaddedPoints<Cfg>] = layer.var<LTSImposedSlipRatesYoffe::TauR>(Cfg());
    parameterToStorageMap.insert({"tau_S", reinterpret_cast<real*>(tauS)});
    parameterToStorageMap.insert({"tau_R", reinterpret_cast<real*>(tauR)});
  });
}

void ImposedSlipRatesYoffeInitializer::fixInterpolatedSTFParameters(DynamicRupture::Layer& layer) {
  dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
    using Cfg = decltype(cfg);
    using real = Real<Cfg>;
    real(*tauS)[misc::NumPaddedPoints<Cfg>] = layer.var<LTSImposedSlipRatesYoffe::TauS>(Cfg());
    real(*tauR)[misc::NumPaddedPoints<Cfg>] = layer.var<LTSImposedSlipRatesYoffe::TauR>(Cfg());
    // ensure that tauR is larger than tauS and that tauS and tauR are greater than 0 (the contrary
    // can happen due to ASAGI interpolation)
    for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
      for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
        tauS[ltsFace][pointIndex] = std::max(static_cast<real>(0.0), tauS[ltsFace][pointIndex]);
        tauR[ltsFace][pointIndex] = std::max(tauR[ltsFace][pointIndex], tauS[ltsFace][pointIndex]);
      }
    }
  });
}

void ImposedSlipRatesGaussianInitializer::addAdditionalParameters(
    std::unordered_map<std::string, void*>& parameterToStorageMap, DynamicRupture::Layer& layer) {
  dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
    using Cfg = decltype(cfg);
    using real = Real<Cfg>;
    real(*riseTime)[misc::NumPaddedPoints<Cfg>] =
        layer.var<LTSImposedSlipRatesGaussian::RiseTime>(Cfg());
    parameterToStorageMap.insert({"rupture_rise_time", reinterpret_cast<real*>(riseTime)});
  });
}

void ImposedSlipRatesDeltaInitializer::addAdditionalParameters(
    std::unordered_map<std::string, void*>& parameterToStorageMap, DynamicRupture::Layer& layer) {}
} // namespace seissol::dr::initializer
