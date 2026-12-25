// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "AcousticMaterial.t.h"
#include "AnisotropicMaterial.t.h"
#include "Attenuation.t.h"
#include "AttenuationFit.t.h"
#include "CoefficientStructure.t.h" // IWYU pragma: keep
#include "CoupledCorrector.t.h"     // IWYU pragma: keep
#include "CurvedBoundary.t.h"       // IWYU pragma: keep
#include "CurvedCell.t.h"           // IWYU pragma: keep
#include "DamageFaultImpedance.t.h"
#include "ElasticMaterial.t.h"
#include "FaceCorrector.t.h" // IWYU pragma: keep
#include "FaceCoupling.t.h"  // IWYU pragma: keep
#include "GodunovState.t.h"
#include "ImpedanceLayout.t.h" // IWYU pragma: keep
#include "InterfaceFlux.t.h"   // IWYU pragma: keep
#include "InverseWeight.t.h"   // IWYU pragma: keep
#include "MaterialConfig.t.h"
#include "MaterialInvariants.t.h"
#include "MaterialSampling.t.h" // IWYU pragma: keep
#include "NodalCorrector.t.h"   // IWYU pragma: keep
#include "NodalEnergy.t.h"      // IWYU pragma: keep
// the volume term and the time derivatives of the solvers whose volume kernel forms the field
#if defined(SEISSOL_KERNELS_LINEARCK) || defined(SEISSOL_KERNELS_STP)
#include "NodalDerivatives.t.h" // IWYU pragma: keep
#include "NodalVolume.t.h"      // IWYU pragma: keep
#endif
#include "PlaneWaveDispersion.t.h" // IWYU pragma: keep
#include "Quantities.t.h"
#include "ViscoAcousticMaterial.t.h"
#include "WeightAdjusted.t.h" // IWYU pragma: keep
