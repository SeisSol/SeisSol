// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_FAULTLOAD_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_FAULTLOAD_H_

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Setup/DynamicRuptureImpedance.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h" // IWYU pragma: keep
#include "WavePropagation/Physics/Impedance.h"      // IWYU pragma: keep
#include "WavePropagation/Physics/ImpedanceBase.h"
#include "WavePropagation/Solver/MaterialOperators.h"

#include <cstddef>

namespace seissol::initializer {

/**
 * The impedance of a fault face between two isotropic solids with the wave speeds `plus` and
 * `minus`, in the form of that between other solids: the P waves carry the component of the
 * traction along the normal, and the S waves those along the two tangents.
 */
template <typename MaterialT>
model::FaultImpedance<MaterialT>
    isotropicFaultImpedance(const seissol::model::IsotropicWaveSpeeds& plus,
                            const seissol::model::IsotropicWaveSpeeds& minus) {
  model::FaultImpedance<MaterialT> impedance;
  impedance.admittancePlus.setZero();
  impedance.admittanceMinus.setZero();
  impedance.eta.setZero();
  impedance.bPlus.setZero();
  impedance.bMinus.setZero();
  impedance.lateralStressPlus.setZero();
  for (std::size_t i = 0; i < 3; ++i) {
    const auto impedanceOf = [&](const seissol::model::IsotropicWaveSpeeds& speeds) {
      return speeds.density * (i == 0 ? speeds.pWaveVelocity : speeds.sWaveVelocity);
    };
    const double ofPlus = impedanceOf(plus);
    const double ofMinus = impedanceOf(minus);
    impedance.admittancePlus(i, i) = 1.0 / ofPlus;
    impedance.admittanceMinus(i, i) = 1.0 / ofMinus;
    impedance.eta(i, i) = ofPlus * ofMinus / (ofPlus + ofMinus);
    impedance.bPlus(i, i) = ofMinus / (ofPlus + ofMinus);
    impedance.bMinus(i, i) = ofPlus / (ofPlus + ofMinus);
  }
  return impedance;
}

/**
 * Sets what the two sides of the plane fault face with the unit vectors `normal`, `tangent1` and
 * `tangent2` contribute to its Riemann problem, each from its quantities in global coordinates
 * (DRGodunovData::loadMatrices, whose columns are dr::friction_law::common::LoadColumns): to the
 * traction of a fault that does not slip, b+ t+ + b- t- + eta (v- - v+), and to the jump of the
 * velocity across it, v- - v+, where t and v are the traction and the velocity of a side in the
 * coordinates of the fault. `impedance` holds eta and b of the face in these coordinates.
 */
template <typename Cfg>
void setLoadMatrices(DRGodunovData<Cfg>& godunovData,
                     const CoordinateT& normal,
                     const CoordinateT& tangent1,
                     const CoordinateT& tangent2,
                     const model::FaultImpedance<seissol::model::MaterialOf<Cfg>>& impedance) {
  using Impedance = seissol::model::ImpedanceCompute<seissol::model::MaterialOf<Cfg>>;

  // from the quantities in global coordinates to those in the coordinates of the fault
  alignas(Alignment) double rotationData[tensor::rotateToFace<Cfg>::size()]{};
  auto rotation = init::rotateToFace<Cfg>::view::create(rotationData);
  seissol::model::getInverseFaceRotationMatrix<Cfg>(normal, tangent1, tangent2, rotation);

  const auto contribution = [&](std::size_t side, std::size_t quantity, std::size_t column) {
    // the sign of the side in the jump of the velocity
    const double sign = side == 0 ? -1.0 : 1.0;
    if (column >= Impedance::Dim) {
      return sign * rotation(Impedance::VelocityIndices[column - Impedance::Dim], quantity);
    }
    const auto& averaging = side == 0 ? impedance.bPlus : impedance.bMinus;
    double value = 0;
    for (std::size_t i = 0; i < Impedance::Dim; ++i) {
      value += averaging(column, i) * rotation(Impedance::TractionIndices[i], quantity) +
               sign * impedance.eta(column, i) * rotation(Impedance::VelocityIndices[i], quantity);
    }
    return value;
  };
  const auto write = [&](std::size_t side, auto matrix) {
    matrix.forall([&](const auto* entry, auto& value) {
      value = static_cast<Real<Cfg>>(contribution(side, entry[0], entry[1]));
    });
  };
  write(0, init::faultLoadMatrix<Cfg>::template view<0>::create(godunovData.loadMatrices[0]));
  write(1, init::faultLoadMatrix<Cfg>::template view<1>::create(godunovData.loadMatrices[1]));
}

} // namespace seissol::initializer

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_FAULTLOAD_H_
