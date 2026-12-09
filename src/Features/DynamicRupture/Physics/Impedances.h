// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_IMPEDANCES_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_IMPEDANCES_H_

#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "WavePropagation/Physics/CommonDatastructures.h"

#include <cstddef>

namespace seissol::dr {

/// The density and the wave speeds of one side of a fault face of the configuration `Cfg`, at the
/// point `point` of it, from the material `material` there. The scalar impedances are formed from
/// them rather than from the material again, which for a poroelastic one would solve its
/// eigenproblem once more.
template <typename Cfg, typename MaterialT>
void setWaveSpeeds(WaveSpeeds<Cfg>& waveSpeeds, std::size_t point, const MaterialT& material) {
  waveSpeeds.density.set(point, material.getDensity());
  waveSpeeds.pWaveVelocity.set(point, material.getPWaveSpeed());
  waveSpeeds.sWaveVelocity.set(point, material.getSWaveSpeed());
}

/// The same from the wave speeds `speeds` of an isotropic material, at every point of the face.
template <typename Cfg>
void setWaveSpeeds(WaveSpeeds<Cfg>& waveSpeeds, const model::IsotropicWaveSpeeds& speeds) {
  waveSpeeds.density.fill(speeds.density);
  waveSpeeds.pWaveVelocity.fill(speeds.pWaveVelocity);
  waveSpeeds.sWaveVelocity.fill(speeds.sWaveVelocity);
}

/**
 * The impedances of the two sides of a fault face of the configuration `Cfg` at the point `point`
 * of it, from the density and the wave speeds on either side there (setWaveSpeeds), and the eta
 * they give the Riemann problem of the face there.
 */
template <typename Cfg>
void setIsotropicImpedance(ImpedancesAndEta<Cfg>& impAndEta,
                           std::size_t point,
                           const WaveSpeeds<Cfg>& plus,
                           const WaveSpeeds<Cfg>& minus) {
  const double zp = plus.density(point) * plus.pWaveVelocity(point);
  const double zpNeig = minus.density(point) * minus.pWaveVelocity(point);
  const double zs = plus.density(point) * plus.sWaveVelocity(point);
  const double zsNeig = minus.density(point) * minus.sWaveVelocity(point);

  impAndEta.zp.set(point, zp);
  impAndEta.zpNeig.set(point, zpNeig);
  impAndEta.zs.set(point, zs);
  impAndEta.zsNeig.set(point, zsNeig);

  impAndEta.invZp.set(point, 1.0 / zp);
  impAndEta.invZpNeig.set(point, 1.0 / zpNeig);
  impAndEta.invZs.set(point, 1.0 / zs);
  impAndEta.invZsNeig.set(point, 1.0 / zsNeig);

  impAndEta.etaP.set(point, 1.0 / (1.0 / zp + 1.0 / zpNeig));
  impAndEta.invEtaS.set(point, 1.0 / zs + 1.0 / zsNeig);
  impAndEta.etaS.set(point, 1.0 / (1.0 / zs + 1.0 / zsNeig));
}

/// The same at every point of the face that carries an impedance of its own.
template <typename Cfg>
void setIsotropicImpedance(ImpedancesAndEta<Cfg>& impAndEta,
                           const WaveSpeeds<Cfg>& plus,
                           const WaveSpeeds<Cfg>& minus) {
  for (std::size_t point = 0; point < ImpedancePoints<Cfg>; ++point) {
    setIsotropicImpedance<Cfg>(impAndEta, point, plus, minus);
  }
}

} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_IMPEDANCES_H_
