// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ImposedSlipRatesInitializer.h"

#include "Core/Common/MultipleSimulations.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Memory/Tree/Layer.h"
#include "DynamicRupture/FaultGeometry.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Kernels/Precision.h"
#include "Simulation/ParameterDB.h"
#include "Simulation/SeisSol.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <utils/logger.h>
#include <vector>

namespace seissol::dr::initializer {
void ImposedSlipRatesInitializer::initializeFault(DynamicRupture::Storage& drStorage) {
  logInfo() << "Initializing Fault, using a quadrature rule with " << misc::NumBoundaryGaussPoints
            << " points.";
  for (auto& layer : drStorage.leaves(Ghost)) {

    // parameters to be read from fault parameters yaml file
    std::unordered_map<std::string, real*> parameterToStorageMap;

    auto* imposedSlipDirection1 = layer.var<LTSImposedSlipRates::ImposedSlipDirection1>();
    auto* imposedSlipDirection2 = layer.var<LTSImposedSlipRates::ImposedSlipDirection2>();
    auto* onsetTime = layer.var<LTSImposedSlipRates::OnsetTime>();

    // First read slip in strike/dip direction. Later we will rotate this to the face aligned
    // coordinate system.
    using VectorOfArraysT = std::vector<std::array<real, misc::NumPaddedPoints>>;
    VectorOfArraysT strikeSlip(layer.size());
    VectorOfArraysT dipSlip(layer.size());
    parameterToStorageMap.insert({"strike_slip", strikeSlip.data()->data()});
    parameterToStorageMap.insert({"dip_slip", dipSlip.data()->data()});
    parameterToStorageMap.insert({"rupture_onset", reinterpret_cast<real*>(onsetTime)});

    // get additional parameters (for derived friction laws)
    addAdditionalParameters(parameterToStorageMap, layer);

    for (std::size_t i = 0; i < multisim::NumSimulations; ++i) {
      seissol::initializer::FaultParameterDB faultParameterDB(i);
      // read parameters from yaml file
      for (const auto& parameterStoragePair : parameterToStorageMap) {
        faultParameterDB.addParameter(parameterStoragePair.first, parameterStoragePair.second);
      }
      const auto faceIDs = getFaceIDsInIterator(layer);
      queryModel(faultParameterDB, faceIDs, i);
    }

    rotateSlipToFaultCS(layer, strikeSlip, dipSlip, imposedSlipDirection1, imposedSlipDirection2);

    const auto sourceCount = stressSourceCount(*drParameters_);
    auto* stressInFaultCS = layer.var<DynamicRupture::StressSourceInFaultCS>();
    auto* pressure = layer.var<DynamicRupture::StressSourcePressure>();
    auto* onset = layer.var<DynamicRupture::StressSourceOnset>();
    auto* riseTime = layer.var<DynamicRupture::StressSourceRiseTime>();
    for (std::uint32_t source = 0; source < sourceCount; ++source) {
      for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
        for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints; ++pointIndex) {
          for (std::uint32_t dim = 0; dim < 6; ++dim) {
            stressInFaultCS[ltsFace * sourceCount + source][dim][pointIndex] = 0;
          }
          pressure[ltsFace * sourceCount + source][pointIndex] = 0;
          onset[ltsFace * sourceCount + source][pointIndex] = 0;
          riseTime[ltsFace * sourceCount + source][pointIndex] = 0;
        }
      }
    }

    // Set initial and nucleation stress to zero, these are not needed for this FL

    fixInterpolatedSTFParameters(layer);

    initializeOtherVariables(layer);
  }
}

void ImposedSlipRatesInitializer::rotateSlipToFaultCS(
    DynamicRupture::Layer& layer,
    const std::vector<std::array<real, misc::NumPaddedPoints>>& strikeSlip,
    const std::vector<std::array<real, misc::NumPaddedPoints>>& dipSlip,
    real (*imposedSlipDirection1)[misc::NumPaddedPoints],
    real (*imposedSlipDirection2)[misc::NumPaddedPoints]) {
  for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
    const auto& drFaceInformation = layer.var<DynamicRupture::FaceInformation>();
    const auto meshFace = drFaceInformation[ltsFace].meshFace;
    // the frame of the fault at each of its points, which turns along a curved face
    const auto frames = faultFramesAtPoints(meshFace, seissolInstance_.meshReader());

    for (uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints; ++pointIndex) {
      const auto& frame = frames[quadraturePointOf(pointIndex).value_or(0)];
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
    std::unordered_map<std::string, real*>& parameterToStorageMap, DynamicRupture::Layer& layer) {
  real(*tauS)[misc::NumPaddedPoints] = layer.var<LTSImposedSlipRatesYoffe::TauS>();
  real(*tauR)[misc::NumPaddedPoints] = layer.var<LTSImposedSlipRatesYoffe::TauR>();
  parameterToStorageMap.insert({"tau_S", reinterpret_cast<real*>(tauS)});
  parameterToStorageMap.insert({"tau_R", reinterpret_cast<real*>(tauR)});
}

void ImposedSlipRatesYoffeInitializer::fixInterpolatedSTFParameters(DynamicRupture::Layer& layer) {
  real(*tauS)[misc::NumPaddedPoints] = layer.var<LTSImposedSlipRatesYoffe::TauS>();
  real(*tauR)[misc::NumPaddedPoints] = layer.var<LTSImposedSlipRatesYoffe::TauR>();
  // ensure that tauR is larger than tauS and that tauS and tauR are greater than 0 (the contrary
  // can happen due to ASAGI interpolation)
  for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
    for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints; ++pointIndex) {
      tauS[ltsFace][pointIndex] = std::max(static_cast<real>(0.0), tauS[ltsFace][pointIndex]);
      tauR[ltsFace][pointIndex] = std::max(tauR[ltsFace][pointIndex], tauS[ltsFace][pointIndex]);
    }
  }
}

void ImposedSlipRatesGaussianInitializer::addAdditionalParameters(
    std::unordered_map<std::string, real*>& parameterToStorageMap, DynamicRupture::Layer& layer) {
  real(*riseTime)[misc::NumPaddedPoints] = layer.var<LTSImposedSlipRatesGaussian::RiseTime>();
  parameterToStorageMap.insert({"rupture_rise_time", reinterpret_cast<real*>(riseTime)});
}

void ImposedSlipRatesDeltaInitializer::addAdditionalParameters(
    std::unordered_map<std::string, real*>& parameterToStorageMap, DynamicRupture::Layer& layer) {}
} // namespace seissol::dr::initializer
