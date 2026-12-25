// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Datastructures.h"

#include "Equations/Setup.h" // IWYU pragma: keep
#include "Equations/elastic/Model/Datastructures.h"
#include "Model/CommonDatastructures.h"

#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <string_view>

// Also if we don't use poroelastic materials, the material has to be properly defined
// such that e.g. seissol::Interoperability::initializeModel work without ifdefs
#include "Numerical/Eigenvalues.h"
double seissol::model::PoroElasticMaterial::getPWaveSpeed() const {
  eigenvalues::Eigenpair<std::complex<double>, NumQuantities> eigendecomposition;
  std::array<std::complex<double>, NumQuantities * NumQuantities> atValues{};

  // the setup of the material exists in builds with a configuration of it, which the space-time
  // predictor advances
#ifdef SEISSOL_KERNELS_STP
  auto at = yateto::DenseTensorView<2, std::complex<double>>(atValues.data(),
                                                             {NumQuantities, NumQuantities});

  seissol::model::MaterialSetup<PoroElasticMaterial>::getTransposedCoefficientMatrix(*this, 0, at);
#endif

  // LAPACK where it is linked, as for every eigenvalue decomposition of this material
  seissol::eigenvalues::computeEigenvalues<eigenvalues::LapackIfLinked>(atValues,
                                                                        eigendecomposition);
  double maxEv = std::numeric_limits<double>::lowest();
  for (std::size_t i = 0; i < NumQuantities; i++) {
    maxEv = eigendecomposition.values.at(i).real() > maxEv ? eigendecomposition.values.at(i).real()
                                                           : maxEv;
  }
  return maxEv;
}

std::string_view seissol::model::PoroElasticMaterial::violatedCondition() const {
  const auto elastic = ElasticMaterial::violatedCondition();
  if (!elastic.empty()) {
    return elastic;
  }
  if (!std::isfinite(bulkSolid) || bulkSolid <= 0) {
    return "0 < bulk_solid < inf";
  }
  if (!std::isfinite(porosity) || porosity <= 0 || porosity > 1) {
    return "0 < porosity <= 1";
  }
  if (std::isnan(permeability) || permeability <= 0) {
    return "0 < permeability";
  }
  if (!std::isfinite(tortuosity) || tortuosity <= 0) {
    return "0 < tortuosity < inf";
  }
  if (!std::isfinite(bulkFluid) || bulkFluid <= 0) {
    return "0 < bulk_fluid < inf";
  }
  if (!std::isfinite(rhoFluid) || rhoFluid <= 0) {
    return "0 < rho_fluid < inf";
  }
  if (!std::isfinite(viscosity) || viscosity < 0) {
    return "0 <= viscosity < inf";
  }
  if (std::isnan(interfaceConductance) || interfaceConductance < 0) {
    return "0 <= interface_conductance";
  }
  // The speeds of the three waves are real if both the strain energy and the kinetic energy of the
  // solid and the fluid together are positive: M > 0 and rho1 > 0 of getAdditionalParameters().
  if (lambda + 2 * mu / 3 >= bulkSolid * (1 - porosity + porosity * bulkSolid / bulkFluid)) {
    return "lambda + 2/3 mu < bulk_solid (1 - porosity + porosity bulk_solid / bulk_fluid)";
  }
  if ((1 - porosity) * rho + porosity * rhoFluid * (1 - 1 / tortuosity) <= 0) {
    return "0 < (1 - porosity) rho + porosity rho_fluid (1 - 1 / tortuosity)";
  }
  return {};
}
