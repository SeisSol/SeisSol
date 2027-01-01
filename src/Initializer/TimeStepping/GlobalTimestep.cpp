// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "GlobalTimestep.h"

#include "Common/ConfigDispatch.h"
#include "Equations/Datastructures.h"
#include "Initializer/ParameterDB.h"
#include "Initializer/Parameters//SeisSolParameters.h"
#include "Initializer/Parameters/LtsParameters.h"
#include "Initializer/Parameters/ModelParameters.h"
#include "Initializer/Parameters/SimulationFiles.h"
#include "Numerical/TraceConstant.h"
#include "Parallel/MPI.h"

#include <Eigen/Core>
#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <mpi.h>
#include <numbers>
#include <vector>

namespace seissol::initializer {

double CellTimestep::traceLimit(std::size_t convergenceOrder) {
  // from the order 0 on
  constexpr std::array<double, 13> Limits{
      1.99, 1.99, 1.99, 1.99, 1.987, 1.979, 1.971, 1.954, 1.93, 1.90, 1.85, 1.82, 1.76};
  return convergenceOrder < Limits.size() ? Limits.at(convergenceOrder) : 2 * std::numbers::ln2;
}

CellTimestep::CellTimestep(const parameters::TimeSteppingParameters& timeStepping,
                           std::size_t convergenceOrder)
    : cfl_(timeStepping.cfl), convergenceOrder_(convergenceOrder) {
  if (timeStepping.cflRule == parameters::CflRule::TraceConstant) {
    traceLimit_ = traceLimit(convergenceOrder);
    traceConstant_ = &numerical::TraceConstant::ofOrder(convergenceOrder);
  }
}

double CellTimestep::operator()(const std::array<Eigen::Vector3d, 4>& vertices,
                                double pWaveVel,
                                double maximumAllowedTimeStep) const {
  const auto& x = vertices;
  Eigen::Matrix4d a;
  a << x[0](0), x[0](1), x[0](2), 1.0, x[1](0), x[1](1), x[1](2), 1.0, x[2](0), x[2](1), x[2](2),
      1.0, x[3](0), x[3](1), x[3](2), 1.0;

  const double alpha = a.determinant();
  const double nabc = (x[1] - x[0]).cross(x[2] - x[0]).norm();
  const double nabd = (x[1] - x[0]).cross(x[3] - x[0]).norm();
  const double nacd = (x[2] - x[0]).cross(x[3] - x[0]).norm();
  const double nbcd = (x[2] - x[1]).cross(x[3] - x[1]).norm();

  if (traceConstant_ != nullptr) {
    // the inverse heights are the norms over |alpha|, with which the constant scales
    const double constant = (*traceConstant_)({nabc, nabd, nacd, nbcd});
    return std::fmin(maximumAllowedTimeStep,
                     cfl_ * traceLimit_ * std::fabs(alpha) / (constant * pWaveVel));
  }

  const double insphere = std::fabs(alpha) / (nabc + nabd + nacd + nbcd);
  return std::fmin(maximumAllowedTimeStep,
                   cfl_ * 2.0 * insphere / (pWaveVel * (2 * convergenceOrder_ - 1)));
}

double CellTimestep::leastRelativeStep() const {
  if (traceConstant_ != nullptr) {
    return cfl_;
  }
  // The inverse heights add up to the inverse radius of the insphere, and the trace constant is a
  // convex and symmetric function of them. So for a given insphere, it is smallest if all heights
  // are equal, four times the radius (1 here), as those of a regular tetrahedron.
  const double constant =
      numerical::TraceConstant::exact(convergenceOrder_, {0.25, 0.25, 0.25, 0.25});
  return cfl_ * 2.0 / (2 * convergenceOrder_ - 1) * constant / traceLimit(convergenceOrder_);
}

GlobalTimestep
    computeTimesteps(const seissol::initializer::CellToVertexArray& cellToVertex,
                     const seissol::initializer::parameters::SeisSolParameters& seissolParams) {
  GlobalTimestep timestep;
  timestep.cellTimeStepWidths.resize(cellToVertex.size);

  // every cell with the material and the order of the configuration of its mesh group; the
  // material file is queried for the cells of each configuration separately, since another
  // material need not be defined in their groups. The copies of a cell, which hold the simulations
  // of the run, step together, and so a cell takes the smallest time step that the materials of
  // the simulations allow.
  const auto& model = seissolParams.model;
  const auto configs = model.configs();
  const parameters::SimulationFiles materialFiles(model.materialFileNames);
  std::ranges::fill(timestep.cellTimeStepWidths, std::numeric_limits<double>::infinity());
  for (const auto config : configs) {
    std::vector<std::size_t> cells;
    for (std::size_t cell = 0; cell < cellToVertex.size; ++cell) {
      if (configs.size() == 1 || model.configOfGroup(cellToVertex.elementGroups(cell)) == config) {
        cells.push_back(cell);
      }
    }
    if (cells.empty()) {
      continue;
    }
    const auto cellsOfConfig =
        configs.size() == 1 ? cellToVertex
                            : seissol::initializer::CellToVertexArray::subset(cellToVertex, cells);

    dispatchConfig(config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      using Material = seissol::model::MaterialOf<Cfg>;

      const CellTimestep cellTimestep(seissolParams.timeStepping, Cfg::ConvergenceOrder);
      const auto queryGen = seissol::initializer::getBestQueryGenerator<Material>(
          model.useCellHomogenizedMaterial, cellsOfConfig, Cfg::ConvergenceOrder);
      for (const auto& materialFile : materialFiles.files) {
        std::vector<Material> materials(cellsOfConfig.size);
        seissol::initializer::MaterialParameterDB<Material> parameterDB;
        parameterDB.setMaterialVector(&materials);
        parameterDB.evaluateModel(materialFile, *queryGen);

        // as for the run (see initializeCellMaterial): the waves of an anelastic material travel
        // with the moduli of the attenuation fit, which are higher than those of its file
#pragma omp parallel for schedule(static)
        for (std::size_t i = 0; i < materials.size(); ++i) {
          materials[i].initialize(model);
        }

        for (std::size_t i = 0; i < cellsOfConfig.size; ++i) {
          const double pWaveVel = materials[i].getMaxWaveSpeed();
          const std::array<Eigen::Vector3d, 4> vertices = cellsOfConfig.elementCoordinates(i);
          const auto materialMaxTimestep = materials[i].maximumTimestep();
          const auto cellMaxTimestep =
              std::min(materialMaxTimestep, seissolParams.timeStepping.maxTimestepWidth);
          timestep.cellTimeStepWidths[cells[i]] =
              std::min(timestep.cellTimeStepWidths[cells[i]],
                       cellTimestep(vertices, pWaveVel, cellMaxTimestep));
        }
      }
    });
  }

  const auto minmaxCellPosition = std::ranges::minmax_element(timestep.cellTimeStepWidths);

  const double localMinTimestep = *minmaxCellPosition.min;
  const double localMaxTimestep = *minmaxCellPosition.max;

  timestep.globalMinTimeStep = seissol::Mpi::mpi.allreduce(localMinTimestep, MPI_MIN);
  timestep.globalMaxTimeStep = seissol::Mpi::mpi.allreduce(localMaxTimestep, MPI_MAX);
  return timestep;
}
} // namespace seissol::initializer
