// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "CohesiveZoneReport.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Json.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/HostData.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Modules/Modules.h"
#include "Core/Numerical/Statistics.h"
#include "Core/Parallel/MPI.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Output/CohesiveZone.h"
#include "Features/DynamicRupture/Output/FacePlace.h"
#include "Features/DynamicRupture/Physics/Weakening.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/CommonDatastructures.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <mpi.h>
#include <sstream>
#include <string>
#include <utility>
#include <utils/logger.h>

namespace seissol::dr::output {

namespace {

/// The share of the area that has ruptured with the narrowest cohesive zones, which the mesh need
/// not resolve: the time of a rupture is not smooth e.g. where two fronts meet.
constexpr double NarrowShare = 0.05;

/// The cohesive zones of a rupture on the faces of the faults, by the area of these.
struct CohesiveZones {
  /// their widths (m)
  statistics::Distribution widths;
  /// how many faces that is
  statistics::Distribution faces;
  /// how large the faces may be there for the order of their cells (m)
  statistics::Distribution sizes;
  /// the area (m^2) of the faces that are larger
  double coarse{0};
  /// the least of the size that a face may have over the one it has, and this face among those of
  /// the faults of the mesh
  double least{std::numeric_limits<double>::infinity()};
  std::size_t leastAt{0};

  /// Adds a zone of the width `width` (m) on the part `area` (m^2) of the face `meshFace` of the
  /// faults, which has the size `size` (m) and lies between cells of the order `order`.
  void add(double width, double area, double size, std::size_t order, std::size_t meshFace) {
    const double sufficient = width / requiredFaces(order);
    widths.add(width, area);
    faces.add(width / size, area);
    sizes.add(sufficient, area);
    coarse += size > sufficient ? area : 0;
    if (sufficient / size < least) {
      least = sufficient / size;
      leastAt = meshFace;
    }
  }
};

/// Whether the face `face` of a layer counts for the simulation `simulation` of the run on this
/// rank.
template <typename Cfg>
bool countsFor(const DRFaceInformation& face, std::size_t simulation) {
  return face.plusSideOnThisRank && face.copy == simulation / Cfg::NumSimulations;
}

/// Adds the zones that the rupture of the simulation `simulation` had on the faces of `layer`.
template <typename Cfg>
void addZones(const DynamicRupture::Layer& layer,
              const geometry::MeshReader& mesh,
              std::size_t simulation,
              CohesiveZones& zones) {
  const auto* ruptureTimes = layer.var<DynamicRupture::RuptureTime>(Cfg());
  const auto* dynStressTimes = layer.var<DynamicRupture::DynStressTime>(Cfg());
  const auto* information = layer.var<DynamicRupture::FaceInformation>();
  const auto* speedsPlus = layer.var<DynamicRupture::WaveSpeedsPlus>();
  const auto* speedsMinus = layer.var<DynamicRupture::WaveSpeedsMinus>();
  for (std::size_t face = 0; face < layer.size(); ++face) {
    if (!countsFor<Cfg>(information[face], simulation)) {
      continue;
    }
    const FaceJacobian jacobian =
        geometry::AffineFaceTransform::fromMeshFault(information[face].meshFace, mesh)
            .refToSpaceJacobian({});
    const auto width = cohesiveZoneWidth<Cfg>(
        ruptureTimes[face],
        dynStressTimes[face],
        simulation % Cfg::NumSimulations,
        jacobian,
        std::max(speedsPlus[face].pWaveVelocity, speedsMinus[face].pWaveVelocity));
    if (width.has_value()) {
      const double area = faceArea(jacobian);
      const double size = faceSize(area);
      zones.add(width.value(), area, size, Cfg::ConvergenceOrder, information[face].meshFace);
    }
  }
}

/// Calls `use` with a function that gives the Weakening at a point of a face of `layer`, under a
/// compression in Pa; not at all for the friction laws that a cohesive zone does not follow from.
template <typename Cfg, typename F>
void withWeakening(const DynamicRupture::Layer& layer,
                   const seissol::initializer::parameters::DRParameters& parameters,
                   F&& use) {
  using friction_law::Weakening;
  using misc::FrictionLawType;
  const auto law = parameters.frictionLawType;
  switch (law) {
  case FrictionLawType::LinearSlipWeakeningLegacy:
  case FrictionLawType::LinearSlipWeakening: {
    const auto* muS = layer.var<LTSLinearSlipWeakening::MuS>(Cfg());
    const auto* muD = layer.var<LTSLinearSlipWeakening::MuD>(Cfg());
    const auto* dC = layer.var<LTSLinearSlipWeakening::DC>(Cfg());
    const auto* cohesion = layer.var<LTSLinearSlipWeakening::Cohesion>(Cfg());
    std::forward<F>(use)([=](std::size_t face, std::size_t point, double compression) {
      return friction_law::linearSlipWeakening(
          muS[face][point], muD[face][point], dC[face][point], cohesion[face][point], compression);
    });
    break;
  }
  case FrictionLawType::RateAndStateAgingLaw:
  case FrictionLawType::RateAndStateAgingNucleation:
  case FrictionLawType::RateAndStateSlipLaw:
  case FrictionLawType::RateAndStateSevereVelocityWeakening:
  case FrictionLawType::RateAndStateFastVelocityWeakening: {
    const auto* a = layer.var<LTSRateAndState::RsA>(Cfg());
    const auto* b = layer.var<LTSRateAndState::RsB>(Cfg());
    const auto* sl0 = layer.var<LTSRateAndState::RsSl0>(Cfg());
    const auto* f0 = layer.var<LTSRateAndState::RsF0>(Cfg());
    const auto* muW = layer.var<LTSRateAndState::RsMuW>(Cfg());
    const auto* state = layer.var<LTSRateAndState::StateVariable>(Cfg());
    const auto* srW = law == FrictionLawType::RateAndStateFastVelocityWeakening
                          ? layer.var<LTSRateAndStateFastVelocityWeakening::RsSrW>(Cfg())
                          : nullptr;
    const auto* flowStress =
        parameters.isViscousFlowOn ? layer.var<LTSViscousFlow::Stress>(Cfg()) : nullptr;
    const auto* flowInverseExponent =
        parameters.isViscousFlowOn ? layer.var<LTSViscousFlow::InverseExponent>(Cfg()) : nullptr;
    const double sr0 = parameters.rsSr0;
    const double weakeningExponent = parameters.weakeningExponent;
    const double logFlowSlipRate =
        parameters.isViscousFlowOn ? std::log(parameters.flowReferenceSlipRate) : 0;
    const auto frictionOf =
        [=](std::size_t face, std::size_t point, double compression) -> Weakening {
      const friction_law::rs::PointParameters local{.a = a[face][point],
                                                    .b = b[face][point],
                                                    .sl0 = sl0[face][point],
                                                    .f0 = f0[face][point],
                                                    .sr0 = sr0,
                                                    .state = state[face][point]};
      switch (law) {
      case FrictionLawType::RateAndStateSlipLaw:
        return friction_law::rs::slipLawWeakening(local, compression);
      case FrictionLawType::RateAndStateSevereVelocityWeakening:
        return friction_law::rs::severeVelocityWeakening(local, compression);
      case FrictionLawType::RateAndStateFastVelocityWeakening:
        return friction_law::rs::fastVelocityWeakening(
            local, srW[face][point], muW[face][point], weakeningExponent, compression);
      default:
        return friction_law::rs::agingLawWeakening(local, compression);
      }
    };
    std::forward<F>(use)([=](std::size_t face, std::size_t point, double compression) -> Weakening {
      const Weakening friction = frictionOf(face, point, compression);
      if (flowStress == nullptr) {
        return friction;
      }
      return friction_law::rs::flowingWeakening(
          friction,
          {.stress = flowStress[face][point],
           .inverseExponent = flowInverseExponent[face][point],
           .logReferenceSlipRate = logFlowSlipRate});
    });
    break;
  }
  default:
    break;
  }
}

/// Adds the zones that a rupture of the simulation `simulation` would have on the faces of `layer`,
/// where `weakeningOf` (see withWeakening()) and the initial stress let it spread.
template <typename Cfg, typename F>
void addExpectedZones(const DynamicRupture::Layer& layer,
                      const seissol::initializer::parameters::DRParameters& parameters,
                      const geometry::MeshReader& mesh,
                      std::size_t simulation,
                      const F& weakeningOf,
                      CohesiveZones& zones) {
  using namespace dr::misc::quantity_indices;
  const auto* information = layer.var<DynamicRupture::FaceInformation>();
  const auto* speedsPlus = layer.var<DynamicRupture::WaveSpeedsPlus>();
  const auto* speedsMinus = layer.var<DynamicRupture::WaveSpeedsMinus>();
  const auto* stresses = layer.var<DynamicRupture::StressSourceInFaultCS>(Cfg());
  const auto* pressures = layer.var<DynamicRupture::StressSourcePressure>(Cfg());
  const auto weights = init::quadweightsF64<Cfg>::view::create(init::quadweightsF64<Cfg>::Values);
  const auto shearModulus = [](const model::IsotropicWaveSpeeds& speeds) {
    return speeds.density * speeds.sWaveVelocity * speeds.sWaveVelocity;
  };
  // thermal pressurization starts from a pressure of its own, which is negative, as the stresses
  const double initialPressure = parameters.isThermalPressureOn ? parameters.initialPressure : 0;
  const auto sourceCount = stressSourceCount(parameters);
  for (std::size_t face = 0; face < layer.size(); ++face) {
    if (!countsFor<Cfg>(information[face], simulation)) {
      continue;
    }
    const double area =
        faceArea(geometry::AffineFaceTransform::fromMeshFault(information[face].meshFace, mesh)
                     .refToSpaceJacobian({}));
    // both sides give way to a slip in the inverse ratio of their shear moduli
    const double modulus =
        2 / (1 / shearModulus(speedsPlus[face]) + 1 / shearModulus(speedsMinus[face]));
    // the initial state is the last one of the sources
    const auto source = (face + 1) * sourceCount - 1;
    for (std::size_t gauss = 0; gauss < misc::NumBoundaryGaussPoints<Cfg>; ++gauss) {
      const auto point = gauss * Cfg::NumSimulations + simulation % Cfg::NumSimulations;
      const double compression = -std::min<double>(
          stresses[source][XX][point] + pressures[source][point] - initialPressure, 0);
      const double strike = stresses[source][XY][point];
      const double dip = stresses[source][XZ][point];
      const auto weakening = weakeningOf(face, point, compression);
      if (canRupture(weakening, misc::magnitude(strike, dip))) {
        // (the weights add up to the area of the reference triangle)
        zones.add(expectedCohesiveZoneWidth(weakening, modulus),
                  2 * weights(gauss) * area,
                  faceSize(area),
                  Cfg::ConvergenceOrder,
                  information[face].meshFace);
      }
    }
  }
}

/**
 * Says how wide the cohesive zones `zones` of all ranks were, or (`expected`) would be, and whether
 * the faces of the faults of `mesh` resolve them, for the simulation `simulation` of
 * `simulationCount`. Adds the numbers to `summary`, the list for the summary of the run. Nothing
 * without any zones. Collective.
 */
void report(CohesiveZones& zones,
            const geometry::MeshReader& mesh,
            std::size_t simulationCount,
            std::size_t simulation,
            bool expected,
            json::Value& summary) {
  zones.widths.sumOverRanks();
  zones.faces.sumOverRanks();
  zones.sizes.sumOverRanks();
  const double coarseArea = Mpi::mpi.allreduce(zones.coarse, MPI_SUM);
  const double area = zones.widths.weight();
  if (area == 0) {
    return;
  }

  const double width = zones.widths.quantile(0.5);
  const double narrowWidth = zones.widths.quantile(NarrowShare);
  const double faces = zones.faces.quantile(0.5);
  const double narrowFaces = zones.faces.quantile(NarrowShare);
  const double size = zones.sizes.quantile(NarrowShare);

  const auto prefix =
      simulationCount > 1 ? "Simulation " + std::to_string(simulation) + ": " : std::string();
  std::ostringstream widths;
  widths << std::setprecision(4) << prefix << "The cohesive zone ";
  if (expected) {
    widths << "of a rupture at " << ExpectedRuptureSpeed * 100 << " % of the shear wave speed ";
  }
  const auto* const is = expected ? "would be " : "was ";
  widths << is << width << " m wide, or " << faces << " faces of the faults (medians over the "
         << area / 1e6 << " km^2 that " << (expected ? "can rupture" : "have ruptured")
         << "); on 5 % of this area, it " << is << "at most " << narrowWidth << " m, or "
         << narrowFaces << " faces.";
  logInfo() << widths.str().c_str();
  std::ostringstream verdict;
  verdict << std::setprecision(4) << prefix;
  if (coarseArea > NarrowShare * area) {
    const auto least = Mpi::mpi.allreduce(zones.least, MPI_MIN);
    const auto place = facePlace(mesh, zones.leastAt, zones.least == least);
    verdict << "On " << coarseArea / area * 100 << " % of the area that "
            << (expected ? "can rupture" : "has ruptured")
            << ", the faces of the faults are too large to resolve the cohesive zone in the order "
               "of their cells, most of all "
            << place << "; the rupture may be inaccurate. Faces of up to " << size
            << " m resolve it on 95 % of the area.";
    logWarning() << verdict.str().c_str();
  } else {
    verdict << "The faces of the faults resolve that in the order of their cells; those of up to "
            << size << " m do on 95 % of the area.";
    logInfo() << verdict.str().c_str();
  }

  json::Value entry;
  entry["simulation"] = simulation;
  entry["area"] = area;
  entry["width"]["median"] = width;
  entry["width"]["narrow"] = narrowWidth;
  entry["faces"]["median"] = faces;
  entry["faces"]["narrow"] = narrowFaces;
  entry["coarseArea"] = coarseArea;
  entry["sufficientSize"] = size;
  summary.push(std::move(entry));
}

} // namespace

CohesiveZoneReport::CohesiveZoneReport(Modules& modules,
                                       const geometry::MeshReader& mesh,
                                       DynamicRupture::Storage& faces,
                                       std::size_t simulationCount)
    : mesh_(&mesh), faces_(&faces), simulationCount_(simulationCount) {
  // (only the one at the end of the run, for the data on the host)
  setSyncInterval(std::numeric_limits<double>::infinity());
  modules.registerHook(*this, ModuleHook::SynchronizationPoint);
  modules.registerHook(*this, ModuleHook::SimulationEnd);
}

seissol::initializer::HostData CohesiveZoneReport::hostData() const {
  seissol::initializer::HostData data;
  data.add<DynamicRupture::RuptureTime>(*faces_);
  data.add<DynamicRupture::DynStressTime>(*faces_);
  return data;
}

void CohesiveZoneReport::simulationEnd() {
  for (std::size_t simulation = 0; simulation < simulationCount_; ++simulation) {
    CohesiveZones zones;
    for (const auto& layer : faces_->leaves(Ghost)) {
      dispatchConfig(layer.getIdentifier().config,
                     [&](auto cfg) { addZones<decltype(cfg)>(layer, *mesh_, simulation, zones); });
    }
    report(zones, *mesh_, simulationCount_, simulation, false, summary_);
  }
}

void CohesiveZoneReport::expect(const seissol::initializer::parameters::DRParameters& parameters) {
  for (std::size_t simulation = 0; simulation < simulationCount_; ++simulation) {
    CohesiveZones zones;
    for (const auto& layer : faces_->leaves(Ghost)) {
      dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
        using Cfg = decltype(cfg);
        withWeakening<Cfg>(layer, parameters, [&](const auto& weakeningOf) {
          addExpectedZones<Cfg>(layer, parameters, *mesh_, simulation, weakeningOf, zones);
        });
      });
    }
    report(zones, *mesh_, simulationCount_, simulation, true, expected_);
  }
}

} // namespace seissol::dr::output
