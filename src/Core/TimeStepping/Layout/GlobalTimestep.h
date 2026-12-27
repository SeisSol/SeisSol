// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_GLOBALTIMESTEP_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_GLOBALTIMESTEP_H_
#include "Core/Geometry/CellToVertexArray.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <string>
#include <vector>

namespace seissol::initializer {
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
  // how many times slower the waves of a cell are than its material has them, so that its time step
  // is not below TimeSteppingParameters::minTimestepWidth (Element::slowdown); empty where no cell
  // is slowed down
  std::vector<double> slowdowns;
  double globalMinTimeStep{std::numeric_limits<double>::max()};
  double globalMaxTimeStep{std::numeric_limits<double>::min()};
};

/**
 * The time step of a cell with the @p vertices and the largest wave speed @p pWaveVel by the CFL
 * condition with @p cfl for the order @p convergenceOrder , at most @p maximumAllowedTimeStep .
 */
double computeCellTimestep(const std::array<Eigen::Vector3d, 4>& vertices,
                           double pWaveVel,
                           double cfl,
                           double maximumAllowedTimeStep,
                           std::size_t convergenceOrder);

/// Computes the time steps of the cells of a mesh (see computeTimesteps of the wave propagation).
using TimestepFunction = std::function<GlobalTimestep(const CellToVertexArray& cells)>;
} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_GLOBALTIMESTEP_H_
