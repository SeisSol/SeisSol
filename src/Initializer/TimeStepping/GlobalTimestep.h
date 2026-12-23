// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_INITIALIZER_TIMESTEPPING_GLOBALTIMESTEP_H_
#define SEISSOL_SRC_INITIALIZER_TIMESTEPPING_GLOBALTIMESTEP_H_
#include "Initializer/ParameterDB.h"
#include "Initializer/Parameters/LtsParameters.h"
#include "Numerical/TraceConstant.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <limits>
#include <optional>
#include <string>
#include <vector>

namespace seissol::initializer {
struct GlobalTimestep {
  std::vector<double> cellTimeStepWidths;
  double globalMinTimeStep{std::numeric_limits<double>::max()};
  double globalMaxTimeStep{std::numeric_limits<double>::min()};
};

namespace parameters {
struct SeisSolParameters;
} // namespace parameters

/**
 * The largest time step of the cells of one order by the CFL condition. For a cell with the largest
 * wave speed v, it is
 *
 *  - with CflRule::Insphere: cfl * 2 r / ((2 order - 1) v), for the radius r of the insphere;
 *  - with CflRule::TraceConstant: cfl * 3.8 / (G v), for the trace constant G of the cell (see
 *    numerical::TraceConstant).
 *
 * The number of the latter means the same for all orders and all shapes of a cell: up to 0.5
 * (v dt G = 1.9), no polynomial loses more energy through the boundary within a step than there is
 * in the cell. From 0.526 (v dt G = 2) on, that fails for some flat cells, and in these cells, the
 * step is unstable.
 */
class CellTimestep {
  public:
  CellTimestep(const parameters::TimeSteppingParameters& timeStepping,
               std::size_t convergenceOrder);

  /// The time step of a cell with the @p vertices and the largest wave speed @p pWaveVel , at most
  /// @p maximumAllowedTimeStep .
  [[nodiscard]] double operator()(const std::array<Eigen::Vector3d, 4>& vertices,
                                  double pWaveVel,
                                  double maximumAllowedTimeStep) const;

  private:
  double cfl_;
  std::size_t convergenceOrder_;
  // only for the rule that uses it
  std::optional<numerical::TraceConstant> traceConstant_;
};

GlobalTimestep
    computeTimesteps(const seissol::initializer::CellToVertexArray& cellToVertex,
                     const seissol::initializer::parameters::SeisSolParameters& seissolParams);
} // namespace seissol::initializer

#endif // SEISSOL_SRC_INITIALIZER_TIMESTEPPING_GLOBALTIMESTEP_H_
