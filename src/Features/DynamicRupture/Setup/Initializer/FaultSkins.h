// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_FAULTSKINS_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_FAULTSKINS_H_

#include "Core/Common/Real.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <array>
#include <string>
#include <vector>

/// The skins that the fault files give the faults between porous media (see dr::FaultSkin), in
/// addition to those that the regions of the mesh have there.
namespace seissol::dr::initializer {

/// The name in the fault files of the hydraulic conductance (m / (Pa s)) of the core of a fault, a
/// parameter that they may leave out; it is the one of the skin of a porous material.
const std::string& conductanceParameter();

/// The conductance that the fault files give, for all faces of a layer.
template <typename Cfg>
using FaceConductances = std::vector<std::array<Real<Cfg>, misc::NumPaddedPoints<Cfg>>>;

/// Gives the faces of `layer`, which lie between porous media, the skins of the conductances
/// `conductances` on top of those that they have.
template <typename Cfg>
void addSkins(DynamicRupture::Layer& layer, const FaceConductances<Cfg>& conductances);

/// Logs where the faults of `drStorage` hold back the pore fluid, and checks that this goes
/// together with the parameters `drParameters`, once their faces have all of their skins; those of
/// the fault files as well, if they give the conductance (`fromFaultFiles`). Collective over all
/// ranks.
void checkSkins(DynamicRupture::Storage& drStorage,
                const seissol::initializer::parameters::DRParameters& drParameters,
                bool fromFaultFiles);

} // namespace seissol::dr::initializer

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_FAULTSKINS_H_
