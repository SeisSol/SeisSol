// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "FaultSkins.h"

#include "Config.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/MPI.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "WavePropagation/Physics/FaceCoupling.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <mpi.h>
#include <sstream>
#include <string>
#include <utils/logger.h>

namespace seissol::dr::initializer {

namespace {

/// The least and the largest one of several numbers, on all ranks.
struct Range {
  double least{std::numeric_limits<double>::infinity()};
  double largest{-std::numeric_limits<double>::infinity()};

  void add(double value) {
    least = std::min(least, value);
    largest = std::max(largest, value);
  }

  /// Takes the numbers of the other ranks as well; collective.
  void reduce() {
    least = Mpi::mpi.allreduce(least, MPI_MIN);
    largest = Mpi::mpi.allreduce(largest, MPI_MAX);
  }

  /// "1", or "1 to 2"
  [[nodiscard]] std::string text() const {
    std::ostringstream stream;
    stream << least;
    if (least < largest) {
      stream << " to " << largest;
    }
    return stream.str();
  }
};

/// The faces of all faults between porous media, and those that have a skin among them.
struct SkinCount {
  std::size_t faces{0};
  std::size_t skins{0};
  /// the conductance (m / (Pa s)) at the points where it is finite
  Range conductance;
  /// the compliance (m / (Pa s)) of the pores on both sides of the skins
  Range compliance;
};

/// Counts the faces of all layers; collective. A face between two ranks lies on both of them, so
/// every rank counts the sides whose cells it has.
SkinCount countSkins(DynamicRupture::Storage& drStorage) {
  SkinCount count;
  for (auto& layer : drStorage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      if constexpr (HasPoreFluid<Cfg>) {
        const auto* faces = layer.var<DynamicRupture::FaceInformation>();
        const auto* skins = layer.var<DynamicRupture::Skin>(Cfg());
        for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
          const std::size_t sides = faces[ltsFace].readsGhost ? 1 : 2;
          count.faces += sides;
          const auto& skin = skins[ltsFace];
          if (!skin.exists) {
            continue;
          }
          count.skins += sides;
          count.compliance.add(skin.pressureCompliance);
          for (const auto conductance : skin.conductance) {
            if (!std::isinf(conductance)) {
              count.conductance.add(conductance);
            }
          }
        }
      }
    });
  }
  count.faces = Mpi::mpi.allreduce(count.faces, MPI_SUM) / 2;
  count.skins = Mpi::mpi.allreduce(count.skins, MPI_SUM) / 2;
  count.conductance.reduce();
  count.compliance.reduce();
  return count;
}

} // namespace

const std::string& conductanceParameter() {
  static const std::string Name{"interface_conductance"};
  return Name;
}

template <typename Cfg>
void addSkins(DynamicRupture::Layer& layer, const FaceConductances<Cfg>& conductances) {
  if constexpr (HasPoreFluid<Cfg>) {
    auto* skins = layer.var<DynamicRupture::Skin>(Cfg());
    for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
      auto& skin = skins[ltsFace];
      for (std::size_t point = 0; point < misc::NumPaddedPoints<Cfg>; ++point) {
        const double conductance = conductances[ltsFace][point];
        if (!(conductance >= 0)) {
          logError()
              << "A point of the fault has the hydraulic conductance" << conductanceParameter()
              << "=" << conductance
              << "m / (Pa s). It has to be zero, for a fault that seals, or positive; it may "
                 "be infinite, for one that lets the pore fluid pass.";
        }
        skin.exists = skin.exists || !std::isinf(conductance);
        skin.conductance[point] =
            static_cast<Real<Cfg>>(model::seriesConductance(skin.conductance[point], conductance));
      }
    }
  }
}

void checkSkins(DynamicRupture::Storage& drStorage,
                const seissol::initializer::parameters::DRParameters& drParameters,
                bool fromFaultFiles) {
  const auto count = countSkins(drStorage);
  const bool takesMaximum =
      drParameters.strengthPorePressure == misc::StrengthPorePressure::Maximum;

  if (count.skins == 0) {
    if (fromFaultFiles && count.faces == 0) {
      logWarning() << "The fault file gives the hydraulic conductance" << conductanceParameter()
                   << "but no fault lies between porous cells; it has no effect.";
    }
    if (takesMaximum) {
      logWarning()
          << "strengthPorePressure = 'maximum' has no effect: no fault holds back the pore "
             "fluid, so that the pore pressure is the same on both sides of all of them. "
             "See the parameter"
          << conductanceParameter() << "of the fault file.";
    }
    return;
  }

  if (drParameters.strengthNormalStress != misc::StrengthNormalStress::Point) {
    Mpi::mpi.leaveErrorToFirstRank();
    logError()
        << "The strength cannot take the normal stress as a fit over the faces "
           "(strengthNormalStress = 'average' or 'linear') where a fault holds back the pore "
           "fluid. Set strengthNormalStress = 'point', or leave the conductance"
        << conductanceParameter() << "out of the fault file and the material files.";
  }

  std::ostringstream message;
  message << "The faults hold back the pore fluid at " << count.skins << " of their " << count.faces
          << " faces between porous cells. Their hydraulic conductance is "
          << count.conductance.text()
          << " m / (Pa s); waves find a fault as good as sealed far below the compliance of the "
             "pores on both sides, which is "
          << count.compliance.text() << " m / (Pa s), and as good as open far above it.";
  const auto law = drParameters.frictionLawType;
  if (law != misc::FrictionLawType::NoFault && !misc::imposesSlipRate(law)) {
    message << " The strength takes the " << (takesMaximum ? "larger one" : "mean")
            << " of the pore pressures on both sides.";
  }
  logInfo() << message.str().c_str();
}

// the argument is a type, which the check takes for an expression in template arguments
// NOLINTBEGIN(bugprone-macro-parentheses)
#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template void addSkins<Cfg>(DynamicRupture::Layer & layer,                                       \
                              const FaceConductances<Cfg>& conductances);
// NOLINTEND(bugprone-macro-parentheses)
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::dr::initializer
