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
#include "Features/DynamicRupture/Output/CohesiveZone.h"
#include "Features/DynamicRupture/Output/FacePlace.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <algorithm>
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
    if (!information[face].plusSideOnThisRank ||
        information[face].copy != simulation / Cfg::NumSimulations) {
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

/**
 * Says how wide the cohesive zones `zones` of all ranks were, and whether the faces of the faults
 * of `mesh` resolve them, for the simulation `simulation` of `simulationCount`. Adds the numbers to
 * `summary`, the list for the summary of the run. Nothing without any zones. Collective.
 */
void report(CohesiveZones& zones,
            const geometry::MeshReader& mesh,
            std::size_t simulationCount,
            std::size_t simulation,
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
  widths << std::setprecision(4) << prefix << "The cohesive zone was " << width << " m wide, or "
         << faces << " faces of the faults (medians over the " << area / 1e6
         << " km^2 that have ruptured); on 5 % of this area, it was at most " << narrowWidth
         << " m, or " << narrowFaces << " faces.";
  logInfo() << widths.str().c_str();
  std::ostringstream verdict;
  verdict << std::setprecision(4) << prefix;
  if (coarseArea > NarrowShare * area) {
    const auto least = Mpi::mpi.allreduce(zones.least, MPI_MIN);
    const auto place = facePlace(mesh, zones.leastAt, zones.least == least);
    verdict << "On " << coarseArea / area * 100
            << " % of the area that has ruptured, the faces of the faults are too large to resolve "
               "the cohesive zone in the order of their cells, most of all "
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
    report(zones, *mesh_, simulationCount_, simulation, summary_);
  }
}

} // namespace seissol::dr::output
