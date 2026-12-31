// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "EquilibriumFeature.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Data/DataReader.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Modules/Modules.h"
#include "Core/Numerical/ExactSum.h"
#include "Core/Parallel/Helper.h"
#include "Core/Parallel/MPI.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/TimeManager.h"
#include "Features/Equilibrium/EquilibriumParameters.h"
#include "Features/Equilibrium/Output/RestMonitor.h"
#include "Features/Equilibrium/Setup/StartState.h"
#include "Features/Equilibrium/Setup/StressModel.h"
#include "Features/Equilibrium/Solver/Damping.h"
#include "Features/Equilibrium/Solver/EquilibriumRecorder.h"
#include "Features/Equilibrium/Solver/EquilibriumStage.h"
#include "Features/Equilibrium/Solver/Storage.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <mpi.h>
#include <numbers>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::equilibrium {

namespace {

/// The part of a model that is of rock, or all of it if none is.
struct Model {
  /// its extents and its mean medium
  Block block;
  /// what its walls hold: the sum over their faces of the area times the projection onto the
  /// directions in which nothing moves there
  Eigen::Matrix3d held{Eigen::Matrix3d::Zero()};
};

/// Sums up what the cells of `cells` for which `counts(material)` holds contribute to the model;
/// for all ranks. Collective.
template <typename CountsT>
Model modelOf(const LTS::Storage& cells, const geometry::MeshReader& mesh, const CountsT& counts) {
  const auto& elements = mesh.getElements();
  const auto& vertices = mesh.getVertices();
  constexpr auto Infinity = std::numeric_limits<double>::infinity();
  // the upper ends, and the negative lower ones
  std::array<double, 2 * Cell::Dim> ends{};
  ends.fill(-Infinity);
  // The volume, and the integrals of the density and the moduli over it; and the held directions.
  // (They set the damping, and so the last bits of the stress, which are not to depend on the
  // partition of the mesh.)
  constexpr std::size_t Integrals = 4;
  std::vector<numerical::ExactSum> sums(Integrals + 9);
  for (const auto& layer : cells.leaves(Ghost)) {
    const auto* materials = layer.var<LTS::Material>();
    const auto* information = layer.var<LTS::SecondaryInformation>();
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      const auto& material = *materials[cell].local;
      // (a cell that others keep a copy of counts once)
      if (!counts(material) || information[cell].duplicate != 0 || information[cell].copyId != 0) {
        continue;
      }
      const auto& element = elements[information[cell].meshId];
      for (const auto vertex : element.vertices) {
        for (std::size_t d = 0; d < Cell::Dim; ++d) {
          const auto coordinate = vertices[vertex].coords[d];
          ends[d] = std::max(ends[d], coordinate);
          ends[Cell::Dim + d] = std::max(ends[Cell::Dim + d], -coordinate);
        }
      }
      const double volume = MeshTools::volume(element, vertices);
      sums[0] += volume;
      sums[1] += volume * material.getDensity();
      sums[2] += volume * material.getLambdaBar();
      sums[3] += volume * material.getMuBar();
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        const auto type = element.boundaries[face];
        if (type != FaceType::Roller && type != FaceType::Fixed) {
          continue;
        }
        CoordinateT normal{};
        MeshTools::normal(element, static_cast<int>(face), vertices, normal);
        const Eigen::Vector3d across(normal.data());
        const double area = MeshTools::surface(normal);
        const Eigen::Matrix3d held =
            type == FaceType::Fixed
                ? Eigen::Matrix3d(area * Eigen::Matrix3d::Identity())
                : Eigen::Matrix3d(area / across.squaredNorm() * across * across.transpose());
        for (std::size_t i = 0; i < 9; ++i) {
          sums[Integrals + i] += held.data()[i];
        }
      }
    }
  }
  Mpi::mpi.allreduceContainer(ends, MPI_MAX);
  const auto totals = numerical::sumOverRanks(sums);

  Model model;
  for (std::size_t d = 0; d < Cell::Dim; ++d) {
    model.block.extents[d] = ends[d] + ends[Cell::Dim + d];
  }
  model.block.density = totals[1] / totals[0];
  model.block.lambda = totals[2] / totals[0];
  model.block.mu = totals[3] / totals[0];
  model.held = Eigen::Map<const Eigen::Matrix3d>(&totals[Integrals]);
  return model;
}

/// Warns if the walls leave the model a direction to slide in.
void checkHeld(const Eigen::Matrix3d& held) {
  constexpr double Tolerance = 1e-9;
  const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> directions(held);
  if (directions.eigenvalues()(0) <= Tolerance * directions.eigenvalues()(2)) {
    const Eigen::Vector3d free = directions.eigenvectors().col(0);
    logWarning()
        << "Nothing holds the model along (" << free(0) << free(1) << free(2)
        << "): if its weight pulls that way, e.g. on a slope in a periodic model, it slides"
        << "on and does not come to rest. equilibrium.sides = 'fixed' holds it.";
  }
}

} // namespace

EquilibriumFeature::EquilibriumFeature(RunContext& run,
                                       Settings settings,
                                       GlobalDataStore& globalData,
                                       const geometry::MeshReader& mesh)
    : run_(run), settings_(std::move(settings)), globalData_(globalData), mesh_(mesh) {}

void EquilibriumFeature::addStorage(LTS::Storage& cells) { LTSEquilibrium::addTo(cells); }

void EquilibriumFeature::recordBatches(LTS::Storage& cells) { recordEquilibrium(cells); }

void EquilibriumFeature::initSideConditions(solver::TimeManager& timeManager, LTS::Storage& cells) {
  const auto& parameters = settings_.parameters;
  const auto gravity = settings_.gravitationalAcceleration;

  logInfo() << "The pre-run starts from the stress of" << parameters.stressFile;
  const auto model = run_.modelLoader()(parameters.stressFile, {"x", "y", "z"});
  if (const auto missing = missingStresses(data::suppliedParameters(*model)); !missing.empty()) {
    logError() << "The easi file of the initial stress," << parameters.stressFile
               << ", does not give" << missing << ".";
  }
  auto pressure = initStartState(cells, mesh_, *model, gravity);
  initRates(cells, globalData_, pressure, gravity);

  // how the motion fades, by the rock; the waves in a fluid on top of it fade along with it
  auto [block, held] = modelOf(
      cells, mesh_, [](const model::Material& material) { return material.getMuBar() > 0; });
  if (block.density > 0) {
    checkHeld(held);
  } else {
    block = modelOf(cells, mesh_, [](const model::Material& /*material*/) { return true; }).block;
  }
  const double frequency = slowestFrequency(block, parameters.sides);
  damping_ = parameters.damping.value_or(criticalDamping(frequency));
  const double interval = 1 / frequency;
  constexpr double PatienceIntervals = 100;
  endTime_ = parameters.maximumTime.value_or(PatienceIntervals * interval);
  constexpr double Kilo = 1e3;
  logInfo() << "The rock extends over" << block.extents[0] / Kilo << "x" << block.extents[1] / Kilo
            << "x" << block.extents[2] / Kilo << "km; its slowest oscillation takes about"
            << 2 * std::numbers::pi / frequency << "s. The motion fades at" << damping_
            << "1/s, and the pre-run looks at the stress every" << interval << "s, for up to"
            << endTime_ << "s.";

  for (auto& layer : cells.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      if constexpr (EquilibriumStage<Cfg>::Available) {
        timeManager.addCellStage(
            layer.id(),
            std::make_unique<EquilibriumStage<Cfg>>(
                run_.flopCounter(), globalData_.get<Cfg>(), layer, gravity, damping_));
      } else {
        logError() << "The pre-run for the equilibrium cannot compute in the configuration"
                   << configName(configValue(configIdOf<Cfg>()))
                   << "(on a device, it needs TensorForge).";
      }
    });
  }

  // 1 / k of the slowest oscillation, a wave of the wave number k
  const double reach = std::sqrt((block.lambda + 2 * block.mu) / block.density) / frequency;
  RestMonitor::Settings watched{.tolerance = parameters.tolerance,
                                .reach = reach,
                                .interval = interval,
                                .damping = damping_,
                                .setDamping = {},
                                .stop = settings_.stop,
                                .file = settings_.file,
                                .pressure = std::move(pressure)};
  // (a recorded super-timestep would go on with the damping of its recording)
  if (!parameters.damping.has_value() && !useSuperStepGraphs(run_.env())) {
    watched.setDamping = [this](double damping) { damping_ = damping; };
  }
  run_.writtenFiles().add(watched.file, "equilibrium");
  monitor_ = std::make_unique<RestMonitor>(std::move(watched), cells, mesh_);
  auto& modules = run_.modules();
  modules.registerHook(*monitor_, ModuleHook::SimulationStart);
  modules.registerHook(*monitor_, ModuleHook::SynchronizationPoint);
  modules.registerHook(*monitor_, ModuleHook::SimulationEnd);
}

} // namespace seissol::equilibrium
