// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_MATERIALATPOINT_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_MATERIALATPOINT_H_

#include "Core/Common/Real.h"
#include "Core/Numerical/BasisFunction.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

namespace seissol::initializer {

/**
 * The material of a cell of the configuration `Cfg` at the point `xi` of the reference cell, from
 * the material `samples` inside the cell: each parameter that the samples were queried for is that
 * of the polynomial of the cell that they are projected to. All else, as what derives from the
 * parameters, is that of `ofCell`, the one material of the cell.
 *
 * With this density, a force at the point gives the cell its impulse: the velocity that it gives is
 * a polynomial of the cell, whose integral with the density is the one with the projection of it,
 * i.e. its value at the point. So the polynomial may leave the range of the samples, as it does a
 * bit next to a kink. Next to a strong jump it can leave it far, even change its sign; it goes no
 * further than by half of the end of the range that is closer to zero.
 */
template <typename Cfg>
model::MaterialOf<Cfg> materialAtPoint(const model::MaterialOf<Cfg>& ofCell,
                                       const LTS::NodalMaterialArray<Cfg>& samples,
                                       const Eigen::Vector3d& xi) {
  // the view only reads, but takes its data mutable
  // NOLINTNEXTLINE(cppcoreguidelines-pro-type-const-cast)
  const auto project = init::materialProject<Cfg>::view::create(
      const_cast<Real<Cfg>*>(init::materialProject<Cfg>::Values));
  const basis_function::SampledBasisFunctions<double> basis(
      Cfg::ConvergenceOrder, xi(0), xi(1), xi(2));

  std::array<double, LTS::MaterialNodes<Cfg>> weights{};
  for (std::size_t sample = 0; sample < weights.size(); ++sample) {
    for (std::size_t mode = 0; mode < basis.data().size(); ++mode) {
      if (project.isInRange(mode, sample)) {
        weights[sample] += basis.data()[mode] * project(mode, sample);
      }
    }
  }

  auto material = ofCell;
  for (const auto& [name, member] : model::MaterialOf<Cfg>::ParameterMap) {
    double value = 0;
    double smallest = std::numeric_limits<double>::infinity();
    double largest = -std::numeric_limits<double>::infinity();
    for (std::size_t sample = 0; sample < weights.size(); ++sample) {
      const double atSample = samples[sample].*member;
      value += weights[sample] * atSample;
      smallest = std::min(smallest, atSample);
      largest = std::max(largest, atSample);
    }
    // (without a range, as in a cell of one material, there is nothing to interpolate)
    const double beyond = 0.5 * std::min(std::abs(smallest), std::abs(largest));
    material.*member = smallest < largest ? std::clamp(value, smallest - beyond, largest + beyond)
                                          : samples[0].*member;
  }
  return material;
}

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_MATERIALATPOINT_H_
