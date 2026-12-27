// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Timesteps.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Common/Typedefs.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/SimulationFiles.h"
#include "Core/Geometry/CellGeometry.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/PointGenerators.h"
#include "Core/Geometry/QueryGenerator.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Layout/GlobalTimestep.h"
#include "Core/TimeStepping/LtsParameters.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/LowerOrders.h"
#include "WavePropagation/Setup/MaterialParameterDB.h"
#include "WavePropagation/Setup/MaterialPoints.h"
#include "WavePropagation/Setup/Resolution.h"
#include "WavePropagation/Setup/WeightAdjusted.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <memory>
#include <mpi.h>
#include <numeric>
#include <sstream>
#include <string>
#include <type_traits>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

/// What the time step of a cell came out with, over the points that its material is asked at in all
/// simulations.
struct CellReport {
  // the time step that the wave speeds permit, without the bounds from above, and the one that
  // their mean would permit, with them
  double byWaves{std::numeric_limits<double>::infinity()};
  double byMeanWaves{std::numeric_limits<double>::max()};
  // the speed of the slowest waves, and the ratio between the maximum and the mean one of the
  // fastest
  double slowestWave{std::numeric_limits<double>::infinity()};
  double contrast{1.0};
  // what the spread of its impedances leaves of the time step, and whether they spread by more than
  // the ratio, but smoothly
  double weightAdjustedFactor{1.0};
  bool smooth{false};
};

/// The same for all cells of a rank, for the report of computeTimesteps.
struct TimestepReport {
  std::vector<CellReport> cells;
  // the most points per cell the material was asked at
  std::size_t pointsPerCell{1};
};

/**
 * The time steps of the cells `cells` of the mesh, which `cellsOfConfig` holds, in the
 * configuration `Cfg`, into `timestep`: each the smallest one the materials of the files of the
 * simulations permit; and whether each is weight-adjusted, for any of them. By the variant a cell
 * needs, `adjustedAnyway` says whether it is, or may be, whatever its material does. What
 * `timestep` and `report` held for these cells is overwritten.
 */
template <typename Cfg>
void timestepsOfConfig(const CellToVertexArray& cellsOfConfig,
                       const std::vector<std::size_t>& cells,
                       const parameters::WavePropagationParameters& wavePropagation,
                       const parameters::TimeSteppingParameters& timeStepping,
                       bool plasticity,
                       const parameters::SimulationFiles& materialFiles,
                       const data::ModelLoader& models,
                       const std::array<bool, OperatorVariantCount>& adjustedAnyway,
                       GlobalTimestep& timestep,
                       TimestepReport& report) {
  using Material = seissol::model::MaterialOf<Cfg>;

  // Every point a cell asks for the material at: where the material is sampled inside a cell, the
  // samples the operator is formed at, the points of the faces the flux is integrated at, and the
  // points of the plastic strain where those are others -- so that the time step bounds every wave
  // speed a cell sees.
  std::vector<std::shared_ptr<QueryGenerator>> queryGens;
  // the sets the operator reads the material at, the first ones; whether a cell is weight-adjusted
  // follows from those
  std::size_t operatorSets = 0;
  // the samples of the operator and the points of the faces, where those are asked for
  constexpr std::size_t NoSet = std::numeric_limits<std::size_t>::max();
  std::size_t sampleSet = NoSet;
  std::size_t faceSet = NoSet;
  if (NodalMaterial<Cfg> && wavePropagation.materialNodal) {
    sampleSet = queryGens.size();
    queryGens.push_back(
        std::make_shared<NodalPointGenerator>(cellsOfConfig, materialPoints<Cfg>()));
    // the points of the faces, where the flux reads the material
    faceSet = queryGens.size();
    queryGens.push_back(std::make_shared<FacePointGenerator>(cellsOfConfig, fluxPoints<Cfg>()));
    operatorSets = queryGens.size();
    if constexpr (Material::SupportsPlasticity) {
      if (plasticity && !samePoints(plasticityPoints<Cfg>(), materialPoints<Cfg>())) {
        queryGens.push_back(
            std::make_shared<NodalPointGenerator>(cellsOfConfig, plasticityMaterialPoints<Cfg>()));
      }
    }
  } else {
    queryGens.push_back(getBestQueryGenerator<Material>(
        wavePropagation.useCellHomogenizedMaterial, cellsOfConfig, Cfg::ConvergenceOrder));
  }
  std::size_t pointsPerCell = 0;
  for (const auto& queryGen : queryGens) {
    pointsPerCell += queryGen->outputPerCell();
  }
  report.pointsPerCell = std::max(report.pointsPerCell, pointsPerCell);

  const double weightAdjustedRatio = wavePropagation.weightAdjustedRatio;
  const double weightAdjustedJumpRatio = wavePropagation.weightAdjustedJumpRatio;

  // the modes the projection of ImpedanceJump keeps, at the points of the faces of the cell the
  // material is read at, which are the same in the reference cell for every cell
  const auto facePoints = fluxPoints<Cfg>();
  assert(ImpedanceJump<Cfg>::FacePoints == 0 ||
         ImpedanceJump<Cfg>::FacePoints == Cell::NumFaces * facePoints.size());
  const auto faceBasis = ImpedanceJump<Cfg>::faceBasis([&](std::size_t point) {
    return FacePointGenerator::referencePoint(
        facePoints, point / facePoints.size(), point % facePoints.size());
  });
  // whether a cell asks for that projection at all
  const bool fitsJumps = weightAdjustedRatio > 0.0 && sampleSet != NoSet;

  for (const auto cell : cells) {
    timestep.cellTimeStepWidths[cell] = std::numeric_limits<double>::infinity();
    timestep.weightAdjusted[cell] = 0;
    timestep.curved[cell] = 0;
    timestep.variants[cell] = 0;
    report.cells[cell] = CellReport{};
  }

  for (const auto& materialFile : materialFiles.files) {
    std::vector<std::vector<Material>> materials(queryGens.size());
    for (std::size_t set = 0; set < queryGens.size(); ++set) {
      seissol::initializer::MaterialParameterDB<Material> parameterDB;
      parameterDB.setMaterialVector(&materials[set]);
      parameterDB.evaluate(*models(materialFile, {"x", "y", "z"}), *queryGens[set]);
    }

    for (std::size_t i = 0; i < cellsOfConfig.size; ++i) {
      // the wave speed bounds the cell from above, the material time step from below
      double pWaveVel = 0.0;
      double pWaveVelSum = 0.0;
      auto& ofCell = report.cells[cells[i]];
      double materialMaxTimestep = std::numeric_limits<double>::max();
      ImpedanceSpread spread;
      ImpedanceJump<Cfg> jump(faceBasis);
      // whether the material varies inside the cell: whether a sample differs from the first one
      // in a parameter by more than rounding
      bool materialVaries = false;
      for (std::size_t set = 0; set < queryGens.size(); ++set) {
        const auto perCell = queryGens[set]->outputPerCell();
        for (std::size_t point = 0; point < perCell; ++point) {
          const auto& material = materials[set][i * perCell + point];
          const auto pointWaveVel = material.getMaxWaveSpeed();
          pWaveVel = std::max(pWaveVel, pointWaveVel);
          pWaveVelSum += pointWaveVel;
          ofCell.slowestWave = std::min(ofCell.slowestWave, slowestWaveSpeed(material));
          materialMaxTimestep = std::min(materialMaxTimestep, material.maximumTimestep());
          if (set < operatorSets) {
            spread.add(material);
          }
          if (set == sampleSet && point > 0 && !materialVaries) {
            const auto& first = materials[set][i * perCell];
            for (const auto& [name, member] : Material::ParameterMap) {
              const double reference = first.*member;
              if (std::abs(material.*member - reference) >
                  1.0e-12 * std::max(1.0, std::abs(reference))) {
                materialVaries = true;
              }
            }
          }
          if (fitsJumps && set == sampleSet) {
            jump.add(point, material);
          }
          if (fitsJumps && set == faceSet) {
            jump.addFace(point, material);
          }
        }
      }
      const double pWaveVelMean = pWaveVelSum / static_cast<double>(pointsPerCell);

      const std::array<Eigen::Vector3d, 4> vertices = cellsOfConfig.elementCoordinates(i);
      const auto cellMaxTimestep = std::min(materialMaxTimestep, timeStepping.maxTimestepWidth);
      // a curved cell is as narrow as it is where it is thinnest, which its vertices do not say;
      // that scales what the wave speed permits, not the bounds from above. Only a mesh with curved
      // cells has a map of its own per cell; a straight-sided one keeps its time steps to the bit.
      double thickness = 1.0;
      if (cellsOfConfig.elementTransform) {
        const auto transform = cellsOfConfig.elementTransform(i);
        if constexpr (Curvilinear<Cfg>) {
          if (seissol::geometry::isCurved(*transform, vertices)) {
            timestep.curved[cells[i]] = 1;
          }
        } else if (seissol::geometry::isCurved(*transform, vertices)) {
          // it would compute as the straight one of its vertices
          logError() << "The cell" << cells[i] << "of this rank is curved, but its configuration"
                     << configName(configValue(configIdOf<Cfg>())).c_str()
                     << "has no companion with curved cells in this build.";
        }
        thickness = std::min(1.0, seissol::geometry::relativeThickness(*transform, vertices));
      }
      // what the cell needs of the variants of its configuration (GlobalTimestep::variants): the
      // curved one where it is curved, the nodal one where its material varies
      {
        auto variant = static_cast<std::uint8_t>(OperatorVariant::Standard);
        if (timestep.curved[cells[i]] != 0) {
          variant = static_cast<std::uint8_t>(OperatorVariant::Curved);
        } else if (materialVaries) {
          variant = static_cast<std::uint8_t>(OperatorVariant::Nodal);
        }
        const auto varies = static_cast<std::uint8_t>(
            (materialVaries || (timestep.variants[cells[i]] & 4U) != 0) ? 4U : 0U);
        timestep.variants[cells[i]] = static_cast<std::uint8_t>(
            std::max<std::uint8_t>(variant, timestep.variants[cells[i]] & 3U) | varies);
      }

      // a weight-adjusted cell sees its wave speeds raised by what the lift without material asks
      // for (ImpedanceSpread::timestepFactor)
      double waveSpeedFactor = 1.0;
      // the projection the jump takes is only formed where the spread asks for it
      const double ratio = spread.ratio();
      const bool spreads = isWeightAdjusted(ratio, 1.0, weightAdjustedRatio, 1.0);
      const bool adjusted =
          spreads &&
          isWeightAdjusted(ratio, jump.ratio(), weightAdjustedRatio, weightAdjustedJumpRatio);
      if (adjusted) {
        timestep.weightAdjusted[cells[i]] = 1;
      } else if (spreads) {
        ofCell.smooth = true;
      }
      // (the cells that are weight-adjusted whatever their material does are known once the
      // variants of their neighbours are, see closeVariants)
      if (adjusted ||
          (ratio > UnshortenedSpread && adjustedAnyway.at(timestep.variants[cells[i]] & 3U))) {
        const double factor = spread.timestepFactor(Cfg::ConvergenceOrder);
        ofCell.weightAdjustedFactor = std::min(ofCell.weightAdjustedFactor, factor);
        waveSpeedFactor = 1.0 / factor;
      }

      const auto timestepByWaves = [&](double waveSpeed) {
        return thickness * computeCellTimestep(vertices,
                                               waveSpeed,
                                               timeStepping.cfl,
                                               std::numeric_limits<double>::max(),
                                               Cfg::ConvergenceOrder);
      };
      const double byWaves = timestepByWaves(pWaveVel * waveSpeedFactor);
      timestep.cellTimeStepWidths[cells[i]] =
          std::min(timestep.cellTimeStepWidths[cells[i]], std::min(byWaves, cellMaxTimestep));

      ofCell.byWaves = std::min(ofCell.byWaves, byWaves);
      ofCell.byMeanWaves =
          std::min(ofCell.byMeanWaves, std::min(timestepByWaves(pWaveVelMean), cellMaxTimestep));
      ofCell.contrast = std::max(ofCell.contrast, pWaveVel / pWaveVelMean);
    }
  }
}

/// Logs which frequencies the cells of each configuration resolve, given the cells of this rank in
/// each and the speeds of the slowest waves in them. Collective.
void reportResolution(const CellToVertexArray& cells,
                      const std::vector<ConfigId>& configs,
                      const std::vector<std::vector<std::size_t>>& configCells,
                      const TimestepReport& report) {
  logInfo()
      << "Frequencies (in Hz) that the cells resolve, i.e. at which waves lose at most 5 % of "
         "their amplitude over 50 wavelengths, in all, 99 %, 90 % and half of the volume:";
  for (const auto config : configs) {
    const auto& ofConfig = configCells[config];
    std::vector<double> frequencies(ofConfig.size());
    std::vector<double> volumes(ofConfig.size());
#pragma omp parallel for schedule(static)
    for (std::size_t i = 0; i < ofConfig.size(); ++i) {
      const auto cell = ofConfig[i];
      frequencies[i] = resolvedFrequency(configValue(config).convergenceOrder,
                                         report.cells[cell].slowestWave,
                                         longestEdge(cells, cell));
      const auto vertices = cells.elementCoordinates(cell);
      volumes[i] = std::abs((vertices[1] - vertices[0])
                                .cross(vertices[2] - vertices[0])
                                .dot(vertices[3] - vertices[0])) /
                   6;
    }
    const auto resolved = resolvedByVolume(frequencies, volumes);
    if (resolved[0] > 0) {
      std::ostringstream text;
      text << std::setprecision(3);
      for (std::size_t i = 0; i < resolved.size(); ++i) {
        text << (i == 0 ? "" : ", ") << resolved[i];
      }
      logInfo() << configName(configValue(config)).c_str() << ":" << text.str().c_str();
    }
  }
}

} // namespace

GlobalTimestep computeTimesteps(const CellToVertexArray& cellToVertex,
                                const parameters::RunConfigs& runConfigs,
                                const parameters::WavePropagationParameters& wavePropagation,
                                const parameters::TimeSteppingParameters& timeStepping,
                                bool plasticity,
                                const std::vector<std::string>& materialFileNames,
                                const data::ModelLoader& models) {
  GlobalTimestep timestep;
  timestep.cellTimeStepWidths.resize(cellToVertex.size);
  timestep.weightAdjusted.resize(cellToVertex.size);
  timestep.curved.resize(cellToVertex.size);
  timestep.variants.resize(cellToVertex.size);
  TimestepReport report;
  report.cells.resize(cellToVertex.size);

  // the lower orders of the cells that do not compute in the one of their mesh group, and else zero
  std::vector<std::uint8_t> lowerOrders(cellToVertex.size, 0);
  if (runConfigs.lowerOrders.frequency > 0) {
    lowerOrders = chooseLowerOrders(cellToVertex, runConfigs, materialFileNames, models);
  }

  // the cells `cells` by the configuration they compute in
  const auto byConfig = [&](const std::vector<std::size_t>& cells) {
    std::vector<std::vector<std::size_t>> configCells(builtConfigCount());
    for (const auto cell : cells) {
      const auto config =
          runConfigs.configOfCell(cellToVertex.elementGroups(cell), 0, lowerOrders[cell]);
      configCells[config].push_back(cell);
    }
    return configCells;
  };

  // every cell with the material and the order of the configuration of its mesh group, or with the
  // lower order; the material file is queried for the cells of each configuration separately, since
  // another material need not be defined in their groups. The copies of a cell, which hold the
  // simulations of the run, step together, and so a cell takes the smallest time step that the
  // materials of the simulations allow, and is weight-adjusted where one of them asks for it.
  const auto configs = runConfigs.configs();
  const parameters::SimulationFiles materialFiles(materialFileNames);
  const auto evaluate = [&](const std::vector<std::vector<std::size_t>>& configCells) {
    for (const auto config : configs) {
      const auto& cells = configCells[config];
      // a rank without such cells asks for no point, but it opens the models as the others do:
      // ASAGI opens a file on all ranks together where it shares the data among them
      if (!seissol::Mpi::mpi.allreduce(!cells.empty(), MPI_LOR)) {
        continue;
      }
      const auto cellsOfConfig =
          cells.size() == cellToVertex.size
              ? cellToVertex
              : seissol::initializer::CellToVertexArray::subset(cellToVertex, cells);

      // whether a cell is weight-adjusted, or may be, whatever its material does: as every cell of
      // the companion it computes in is, or for a face towards a medium of another kind that some
      // cells of the run compute in
      std::array<bool, OperatorVariantCount> adjustedAnyway{};
      for (std::size_t variant = 0; variant < adjustedAnyway.size(); ++variant) {
        const auto needed =
            std::max(static_cast<OperatorVariant>(variant), configValue(config).variant);
        const auto companion = variantConfig(baseConfig(config), needed);
        adjustedAnyway[variant] =
            kernels::alwaysWeightAdjusted(companion) ||
            std::ranges::any_of(runConfigs.configsWithCompanions(), [&](ConfigId other) {
              return kernels::weightAdjustedTowards(companion, other);
            });
      }

      // with the most capable companion the build has of the configuration, whose samples bound
      // every cell of it and say which ones need a companion (see OperatorVariant): the time steps
      // are those of a build with that companion alone
      dispatchConfig(config, [&](auto cfg) {
        using Base = decltype(cfg);
        using Curved = CompanionOf<Base, OperatorVariant::Curved>;
        using Nodal = CompanionOf<Base, OperatorVariant::Nodal>;
        using Top = std::conditional_t<!std::is_void_v<Curved>,
                                       Curved,
                                       std::conditional_t<!std::is_void_v<Nodal>, Nodal, Base>>;
        timestepsOfConfig<Top>(cellsOfConfig,
                               cells,
                               wavePropagation,
                               timeStepping,
                               plasticity,
                               materialFiles,
                               models,
                               adjustedAnyway,
                               timestep,
                               report);
      });
    }
  };

  std::vector<std::size_t> allCells(cellToVertex.size);
  std::iota(allCells.begin(), allCells.end(), 0);
  auto configCells = byConfig(allCells);
  evaluate(configCells);

  if (runConfigs.lowerOrders.timestep > 0) {
    std::vector<double> timesteps(cellToVertex.size);
    for (std::size_t cell = 0; cell < cellToVertex.size; ++cell) {
      timesteps[cell] = report.cells[cell].byWaves;
    }
    const auto changed =
        lowerOrdersForTimestep(cellToVertex, runConfigs, timeStepping, timesteps, lowerOrders);
    evaluate(byConfig(changed));
    configCells = byConfig(allCells);
  }

  for (std::size_t cell = 0; cell < cellToVertex.size; ++cell) {
    timestep.variants[cell] |= static_cast<std::uint8_t>(lowerOrders[cell] << 3U);
  }
  if (!runConfigs.lowerOrders.orders.empty()) {
    reportLowerOrders(cellToVertex, runConfigs, lowerOrders);
  }

  reportResolution(cellToVertex, configs, configCells, report);

  const auto minmaxCellPosition = std::ranges::minmax_element(timestep.cellTimeStepWidths);

  const double localMinTimestep = *minmaxCellPosition.min;
  const double localMaxTimestep = *minmaxCellPosition.max;

  timestep.globalMinTimeStep = seissol::Mpi::mpi.allreduce(localMinTimestep, MPI_MIN);
  timestep.globalMaxTimeStep = seissol::Mpi::mpi.allreduce(localMaxTimestep, MPI_MAX);

  if constexpr (AnyCurvilinear) {
    const auto globalCurved = seissol::Mpi::mpi.allreduce(
        static_cast<std::size_t>(std::ranges::count(timestep.curved, 1)), MPI_SUM);
    logInfo() << globalCurved
              << "cells are curved: they are weight-adjusted with their Jacobian determinant and "
                 "take the momentum in the weak form.";
  }

  if (wavePropagation.weightAdjustedRatio > 0.0) {
    std::size_t smooth = 0;
    double minWeightAdjustedFactor = 1.0;
    for (std::size_t cell = 0; cell < cellToVertex.size; ++cell) {
      const auto& ofCell = report.cells[cell];
      smooth += ofCell.smooth && timestep.weightAdjusted[cell] == 0 ? 1 : 0;
      minWeightAdjustedFactor = std::min(minWeightAdjustedFactor, ofCell.weightAdjustedFactor);
    }
    const auto globalWeightAdjusted = seissol::Mpi::mpi.allreduce(
        static_cast<std::size_t>(std::ranges::count(timestep.weightAdjusted, 1)), MPI_SUM);
    const auto globalSmooth = seissol::Mpi::mpi.allreduce(smooth, MPI_SUM);
    const auto globalCells = seissol::Mpi::mpi.allreduce(cellToVertex.size, MPI_SUM);
    const auto globalMinWeightAdjustedFactor =
        seissol::Mpi::mpi.allreduce(minWeightAdjustedFactor, MPI_MIN);
    if (wavePropagation.weightAdjustedJumpRatio > 1.0) {
      logInfo() << globalWeightAdjusted << "of" << globalCells
                << "cells are weight-adjusted: their impedances spread by more than"
                << wavePropagation.weightAdjustedRatio
                << ", and less their projection still by more than"
                << wavePropagation.weightAdjustedJumpRatio << "- their time step is down to"
                << globalMinWeightAdjustedFactor << "times the one their wave speeds permit."
                << globalSmooth << "more spread as far, but smoothly.";
    } else {
      logInfo() << globalWeightAdjusted << "of" << globalCells
                << "cells are weight-adjusted: their impedances spread by more than"
                << wavePropagation.weightAdjustedRatio << "- their time step is down to"
                << globalMinWeightAdjustedFactor << "times the one their wave speeds permit.";
    }
  }

  const auto pointsPerCell = seissol::Mpi::mpi.allreduce(report.pointsPerCell, MPI_MAX);
  if (pointsPerCell > 1) {
    // the largest ratio between the maximum and the mean wave speed of a cell, and the smallest
    // time step bounded by the mean wave speeds
    double maxContrast = 1.0;
    double minMeanTimestep = std::numeric_limits<double>::max();
    for (const auto& ofCell : report.cells) {
      maxContrast = std::max(maxContrast, ofCell.contrast);
      minMeanTimestep = std::min(minMeanTimestep, ofCell.byMeanWaves);
    }
    const auto globalMaxContrast = seissol::Mpi::mpi.allreduce(maxContrast, MPI_MAX);
    const auto globalMinMeanTimestep = seissol::Mpi::mpi.allreduce(minMeanTimestep, MPI_MIN);
    logInfo() << "Material asked for at up to" << pointsPerCell
              << "points per cell. Largest ratio between the maximum and the mean wave speed of a "
                 "cell:"
              << globalMaxContrast << "- the smallest time step is"
              << timestep.globalMinTimeStep / globalMinMeanTimestep
              << "times the one the mean wave speeds would permit.";
  }
  return timestep;
}

std::string ltsUnsupportedMaterial(const parameters::RunConfigs& runConfigs) {
  std::string material;
  for (const auto config : runConfigs.configs()) {
    dispatchConfig(config, [&](auto cfg) {
      using MaterialT = model::MaterialOf<decltype(cfg)>;
      if (!MaterialT::SupportsLTS && material.empty()) {
        material = MaterialT::Text;
      }
    });
  }
  return material;
}

} // namespace seissol::initializer
