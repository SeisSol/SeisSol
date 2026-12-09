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
#include "CoefficientStructure.t.h"
#include "ElasticMaterial.t.h"
#include "FaceCorrector.t.h"
#include "FaceCoupling.t.h"
#include "GodunovState.t.h"
#include "ImpedanceLayout.t.h" // IWYU pragma: keep
#include "InverseWeight.t.h"
#include "MaterialConfig.t.h"
#include "MaterialInvariants.t.h"
#include "MaterialSampling.t.h"
#include "NodalCorrector.t.h"
#include "NodalEnergy.t.h"
// the volume term, the time derivatives and the curved cells of the solvers whose volume kernel
// forms the field
#if defined(SEISSOL_KERNELS_LINEARCK) || defined(SEISSOL_KERNELS_STP)
#include "CurvedCell.t.h"
#include "NodalDerivatives.t.h"
#include "NodalVolume.t.h"
#endif
#include "PlaneWaveDispersion.t.h" // IWYU pragma: keep
#include "Quantities.t.h"
#include "ViscoAcousticMaterial.t.h"
#include "WeightAdjusted.t.h"
