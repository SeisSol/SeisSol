// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ConvergenceReport.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Memory/HostData.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Modules/Modules.h"
#include "Core/Parallel/MPI.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <cstddef>
#include <cstdint>
#include <mpi.h>
#include <string>
#include <utils/logger.h>
#include <vector>

namespace seissol::dr::output {

namespace {

/// What this rank has counted on the faces of the faults whose plus side it holds, which are on no
/// other one.
struct Failures {
  std::uint64_t slipRates{0};
  std::uint64_t states{0};
  std::uint64_t points{0};
  std::uint64_t faces{0};
  /// the most of one face, and this face among those of the faults of the mesh
  std::uint64_t most{0};
  std::size_t mostAt{0};
};

template <typename Cfg>
void addFailures(const DynamicRupture::Layer& layer, Failures& failures) {
  constexpr std::size_t NumPoints = misc::NumBoundaryGaussPoints<Cfg> * Cfg::NumSimulations;
  const auto* slipRates = layer.var<LTSRateAndState::UnconvergedSlipRates>(Cfg());
  const auto* states = layer.var<LTSRateAndState::UnconvergedStates>(Cfg());
  const auto* information = layer.var<DynamicRupture::FaceInformation>();
  for (std::size_t face = 0; face < layer.size(); ++face) {
    if (!information[face].plusSideOnThisRank) {
      continue;
    }
    std::uint64_t faceSlipRates = 0;
    std::uint64_t faceStates = 0;
    std::uint64_t facePoints = 0;
    for (std::size_t point = 0; point < NumPoints; ++point) {
      faceSlipRates += slipRates[face][point];
      faceStates += states[face][point];
      facePoints += (slipRates[face][point] | states[face][point]) != 0 ? 1 : 0;
    }
    failures.slipRates += faceSlipRates;
    failures.states += faceStates;
    failures.points += facePoints;
    failures.faces += facePoints > 0 ? 1 : 0;
    if (faceSlipRates + faceStates > failures.most) {
      failures.most = faceSlipRates + faceStates;
      failures.mostAt = information[face].meshFace;
    }
  }
}

} // namespace

ConvergenceReport::ConvergenceReport(
    Modules& modules,
    const seissol::initializer::parameters::DRParameters& parameters,
    const geometry::MeshReader& mesh,
    DynamicRupture::Storage& faces)
    : parameters_(&parameters), mesh_(&mesh), faces_(&faces) {
  followSyncPoints();
  modules.registerHook(*this, ModuleHook::SynchronizationPoint);
  modules.registerHook(*this, ModuleHook::SimulationEnd);
}

seissol::initializer::HostData ConvergenceReport::hostData() const {
  seissol::initializer::HostData data;
  data.add<LTSRateAndState::UnconvergedSlipRates>(*faces_);
  data.add<LTSRateAndState::UnconvergedStates>(*faces_);
  return data;
}

void ConvergenceReport::processSyncPoint(double time) {
  time_ = time;
  report(reported_ == 0 ? 1 : 2 * reported_);
}

void ConvergenceReport::simulationEnd() {
  report(reported_ + 1);
  if (reported_ == 0) {
    logInfo() << "The friction solve has converged at all points of the faults in all time steps.";
  }
}

void ConvergenceReport::report(std::uint64_t least) {
  Failures failures;
  for (const auto& layer : faces_->leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config,
                   [&](auto cfg) { addFailures<decltype(cfg)>(layer, failures); });
  }

  std::vector<std::uint64_t> sums{
      failures.slipRates, failures.states, failures.points, failures.faces};
  Mpi::mpi.allreduceContainer(sums, MPI_SUM);
  const auto total = sums[0] + sums[1];
  if (total < least) {
    return;
  }
  reported_ = total;

  // the face with the most of them, from the first rank that has it
  const auto most = Mpi::mpi.allreduce(failures.most, MPI_MAX);
  const auto owner =
      Mpi::mpi.allreduce(failures.most == most ? Mpi::mpi.rank() : Mpi::mpi.size(), MPI_MIN);
  std::vector<double> center(3);
  std::vector<std::int64_t> place(3);
  if (Mpi::mpi.rank() == owner) {
    const auto& face = mesh_->getFault()[failures.mostAt];
    CoordinateT point{};
    MeshTools::center(
        mesh_->getElements()[face.element.value()], face.side, mesh_->getVertices(), point);
    center.assign(point.begin(), point.end());
    place = {face.side, static_cast<std::int64_t>(face.globalId), face.tag};
  }
  Mpi::mpi.broadcastContainer(center, owner);
  Mpi::mpi.broadcastContainer(place, owner);

  const auto limit = [](const char* name, std::uint32_t value) {
    return std::string("(") + name + "=" + std::to_string(value) + ")";
  };
  const auto cell = "(side " + std::to_string(place[0]) + " of the cell " +
                    std::to_string(place[1]) + " of the mesh, with the fault tag " +
                    std::to_string(place[2]) + ").";
  logWarning() << "Until" << time_ << "s, the friction solve has stopped at its limits" << sums[0]
               << "times without the slip rate"
               << limit("rsMaxSlipRateUpdates", parameters_->rsMaxNumberSlipRateUpdates).c_str()
               << "and" << sums[1] << "times without the state variable"
               << limit("rsStateUpdates", parameters_->rsNumberStateVariableUpdates).c_str()
               << "having converged: at" << sums[2] << "points of" << sums[3]
               << "faces of the faults. Most of them are," << most << "times, on the face around"
               << center << "in m" << cell.c_str();
}

} // namespace seissol::dr::output
