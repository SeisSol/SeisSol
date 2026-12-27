// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_COMMON_CONSTANTS_H_
#define SEISSOL_SRC_CORE_COMMON_CONSTANTS_H_

#include "Alignment.h"

#include <array>
#include <cstddef>

namespace seissol {

/// The shape of the cells of the mesh, which are tetrahedra: how many faces and vertices they have,
/// and in how many dimensions they lie.
struct Cell {
  static constexpr std::size_t NumFaces = 4;
  static constexpr std::size_t NumVertices = 4;
  static constexpr std::size_t Dim = 3;

  /// the barycenter of the reference cell, in reference coordinates
  static constexpr std::array<double, Dim> ReferenceBarycenter{
      1.0 / (Dim + 1), 1.0 / (Dim + 1), 1.0 / (Dim + 1)};
};

/// a face of a Cell; one dimension and one vertex less
struct Face {
  static constexpr std::size_t NumVertices = Cell::NumVertices - 1;
  static constexpr std::size_t Dim = Cell::Dim - 1;

  /// the number of distinct orientations a face can be seen under from its two adjacent cells
  static constexpr std::size_t NumOrientations = NumVertices;

  /// the barycenter of the reference face, in face coordinates
  static constexpr std::array<double, Dim> ReferenceBarycenter{1.0 / (Dim + 1), 1.0 / (Dim + 1)};
};

/// a point or a direction in space
using CoordinateT = std::array<double, Cell::Dim>;

constexpr auto zeroGuard(std::size_t x) -> std::size_t { return x == 0 ? 1 : x; }

namespace memory {

/**
 * The bytes past the end of a matrix that a kernel on the host may read: the GEMMs of PSpaMM load
 * the rows of A of a whole block of registers also in the last block of rows, where fewer are
 * left, and leave the rows past the end unused. That is 32 bytes past the DOFs of order 6 in double
 * precision with AVX2 (12 rows for the last 8 of 56), and at most 192 bytes among all GEMMs of the
 * order-6 configurations with AVX2; longer vectors read further. A buffer that holds such matrices
 * on its own, such as the DOFs gathered for the receivers, has this much room past its end, lest
 * the reads leave the memory that is mapped (e.g. at the end of a chunk of pinned memory).
 */
constexpr std::size_t KernelReadSlack = 4096;

} // namespace memory

} // namespace seissol

#endif // SEISSOL_SRC_CORE_COMMON_CONSTANTS_H_
