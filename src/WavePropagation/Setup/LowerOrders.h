// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_LOWERORDERS_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_LOWERORDERS_H_

#include "Core/Common/RunConfigs.h"
#include "Core/Data/DataReader.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/TimeStepping/LtsParameters.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace seissol::initializer {

/**
 * The order that each cell computes in instead of the one of the configuration of its mesh group,
 * or zero where it keeps that one (Element::lowerOrder): the lowest one of runConfigs.lowerOrders
 * that resolves waves of the frequency given there in the cell (see largestWaveNumber). That
 * follows from the speed of the slowest waves at its center, in the materials of the files
 * `materialFileNames` of the simulations (which `models` opens), and from its longest edge,
 * averaged over the cell and its neighbors: else, the order would change from cell to cell where
 * their edges are about as long as the bound.
 *
 * The cells at a fault keep their order, and so do the ones whose centers are closer to those than
 * LowerOrders::faultWavelengths of their slowest waves are long at that frequency.
 *
 * `cells` are all cells of this rank, with the functions that say what lies at their faces.
 * Collective.
 */
std::vector<std::uint8_t> chooseLowerOrders(const CellToVertexArray& cells,
                                            const parameters::RunConfigs& runConfigs,
                                            const std::vector<std::string>& materialFileNames,
                                            const data::ModelLoader& models);

/**
 * Lowers the order of the cells whose time step would be shorter than LowerOrders::timestep: to the
 * highest of runConfigs.lowerOrders in which it is not, or to the lowest one if it is in all of
 * them. A cell that shares a face of a fault with such a cell takes the lower order of the two, so
 * that no fault face lies between two orders on account of its cells' size.
 *
 * `timesteps` are the time steps that the wave speeds permit in the orders `lowerOrders`, which the
 * cells of this rank compute in so far (Element::lowerOrder), by the CFL condition of
 * `timeStepping`. Changes `lowerOrders`, and returns the cells where it did, in increasing order.
 * Collective.
 */
std::vector<std::size_t>
    lowerOrdersForTimestep(const CellToVertexArray& cells,
                           const parameters::RunConfigs& runConfigs,
                           const parameters::TimeSteppingParameters& timeStepping,
                           const std::vector<double>& timesteps,
                           std::vector<std::uint8_t>& lowerOrders);

/// Logs how many cells of each configuration of the mesh groups compute in which lower order.
/// Collective.
void reportLowerOrders(const CellToVertexArray& cells,
                       const parameters::RunConfigs& runConfigs,
                       const std::vector<std::uint8_t>& lowerOrders);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_LOWERORDERS_H_
