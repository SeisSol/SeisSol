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
 *  - with CflRule::TraceConstant: cfl * traceLimit(order) / (G v), for the trace constant G of the
 *    cell (see numerical::TraceConstant).
 *
 * The number of the latter means the same for all orders and all shapes of a cell: 1 is the largest
 * step for which it is proven that a cell cannot lose more energy through its boundary than it
 * holds (see traceLimit).
 */
class CellTimestep {
  public:
  /**
   * v dt G for a step with TraceCFL = 1.
   *
   * Up to this number, no polynomial loses more energy through the boundary of a cell within a step
   * than there is in the cell, whatever the shape of the tetrahedron. That is proven up to 2 at the
   * order 2, up to 1.993, 1.987, 1.979, 1.971, 1.954, 1.93, 1.90, 1.85, 1.82 and 1.76 at the orders
   * from 3 to 12, and up to 2 ln 2 = 1.386 at every order. From 2 on, it fails for flat cells of
   * which two vertices almost coincide, and there, the step is unstable. For the orders 2 and 3,
   * 1.99 is a choice of ours, to keep a distance to that.
   */
  [[nodiscard]] static double traceLimit(std::size_t convergenceOrder);

  CellTimestep(const parameters::TimeSteppingParameters& timeStepping,
               std::size_t convergenceOrder);

  /// The time step of a cell with the @p vertices and the largest wave speed @p pWaveVel , at most
  /// @p maximumAllowedTimeStep .
  [[nodiscard]] double operator()(const std::array<Eigen::Vector3d, 4>& vertices,
                                  double pWaveVel,
                                  double maximumAllowedTimeStep) const;

  /// How long the time steps are at least, relative to the largest ones that are known to be stable
  /// (TraceCFL = 1). With CflRule::Insphere, that is so in a regular tetrahedron; in cells of any
  /// other shape, they are even longer in comparison.
  [[nodiscard]] double leastRelativeStep() const;

  private:
  double cfl_;
  std::size_t convergenceOrder_;
  // only for the rule that uses them
  double traceLimit_{};
  const numerical::TraceConstant* traceConstant_{nullptr};
};

GlobalTimestep
    computeTimesteps(const seissol::initializer::CellToVertexArray& cellToVertex,
                     const seissol::initializer::parameters::SeisSolParameters& seissolParams);
} // namespace seissol::initializer

#endif // SEISSOL_SRC_INITIALIZER_TIMESTEPPING_GLOBALTIMESTEP_H_
