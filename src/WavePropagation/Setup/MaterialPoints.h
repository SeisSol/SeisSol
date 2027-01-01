// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_MATERIALPOINTS_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_MATERIALPOINTS_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/PointGenerators.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <array>
#include <cstddef>
#include <string>
#include <vector>

/**
 * The points in a cell of a configuration at which its material is asked for, besides the one
 * material of the cell: where it is sampled inside the cell, where the plastic strain lives, and
 * where the flux of a face is integrated.
 */
namespace seissol::initializer {

/// Where what the features derive from the material inside the cells comes from: whether the run
/// samples the material inside the cells (`sampled`), and else or besides the material files
/// `files` of the simulations, which a feature queries at points of its own and fits with
/// `wavePropagation`.
struct MaterialSource {
  bool sampled{false};
  std::vector<std::string> files;
  parameters::WavePropagationParameters wavePropagation;
};

namespace internal {
/// Reads a point set out of a generated tensor, whatever layout it is stored in.
///
/// The set has as many points as the tensor has rows. Its stored extent may differ in both
/// directions: an aligned layout pads the rows beyond the last point, and a layout that is not
/// aligned starts at the first row holding a nonzero, which for the nodal set is not the point at
/// the origin. A row outside the stored extent reads as zero, which is what it holds.
template <typename InitT, std::size_t Dim>
std::vector<std::array<double, Dim>> pointsOf() {
  const auto nodes = InitT::view::create(const_cast<decltype(+InitT::Values[0])*>(InitT::Values));
  std::vector<std::array<double, Dim>> points(InitT::Shape[0]);
  for (std::size_t i = 0; i < points.size(); ++i) {
    for (std::size_t j = 0; j < Dim; ++j) {
      if (nodes.isInRange(i, j)) {
        points[i][j] = nodes(i, j);
      }
    }
  }
  return points;
}
} // namespace internal

/// The points the material of a cell of the configuration `Cfg` is sampled at (materialNodes): the
/// points of a quadrature rule, all of them inside the cell.
template <typename Cfg>
CellPoints materialPoints() {
  return internal::pointsOf<init::materialNodes<Cfg>, Cell::Dim>();
}

/// The points the plastic strain of a cell of the configuration `Cfg` lives on (vNodes).
template <typename Cfg>
CellPoints plasticityPoints() {
  return internal::pointsOf<init::vNodes<Cfg>, Cell::Dim>();
}

/// The points the material is asked at for the plastic strain of a cell of the configuration `Cfg`:
/// the points it lives on, pulled into the cell by InwardPull, since some sets have points on the
/// faces and at the vertices.
template <typename Cfg>
CellPoints plasticityMaterialPoints() {
  return pulledInward(plasticityPoints<Cfg>());
}

/// The points of the reference face the flux of a face of a cell of the configuration `Cfg` is
/// integrated at (faceQuadPoints).
template <typename Cfg>
FacePoints fluxPoints() {
  return internal::pointsOf<init::faceQuadPoints<Cfg>, Face::Dim>();
}

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_MATERIALPOINTS_H_
