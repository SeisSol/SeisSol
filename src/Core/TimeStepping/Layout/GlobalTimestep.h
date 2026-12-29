// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_GLOBALTIMESTEP_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_GLOBALTIMESTEP_H_
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Numerical/TraceConstant.h"
#include "Core/TimeStepping/LtsParameters.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <string>
#include <vector>

namespace seissol::initializer {
/// The time steps in seconds that the cells of this rank may take at most, and the smallest and the
/// largest of those of all ranks.
struct GlobalTimestep {
  std::vector<double> cellTimeStepWidths;
  // whether a cell is weight-adjusted (see WeightAdjustable), one byte per cell, so that the
  // partitioning can carry it along with the time step it went into
  std::vector<std::uint8_t> weightAdjusted;
  // whether a cell is curved (see initializer::CurvedCell), the same way
  std::vector<std::uint8_t> curved;
  // what a cell needs of the variants of its configuration (see OperatorVariant), the same way: the
  // variant in the low two bits (curved where it is curved and the build has curved companions,
  // nodal where its material varies inside it), and in the third whether its material varies; the
  // bits above hold the order that it computes in instead of the one of its mesh group, or zero
  // (Element::lowerOrder)
  std::vector<std::uint8_t> variants;
  double globalMinTimeStep{std::numeric_limits<double>::max()};
  double globalMaxTimeStep{std::numeric_limits<double>::min()};
};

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
  CellTimestep(double cfl, parameters::CflRule cflRule, std::size_t convergenceOrder);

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
  const numerical::TraceConstant* traceConstant_{nullptr};
};

/// Computes the time steps of the cells of a mesh (see computeTimesteps of the wave propagation).
using TimestepFunction = std::function<GlobalTimestep(const CellToVertexArray& cells)>;
} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_GLOBALTIMESTEP_H_
