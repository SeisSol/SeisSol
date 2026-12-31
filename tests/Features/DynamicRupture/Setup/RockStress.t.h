// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_ROCKSTRESS_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_ROCKSTRESS_T_H_

#include <doctest.h>

#include "Core/Common/Constants.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Quadrature.h"
#include "Core/Parallel/MPI.h"
#include "Features/DynamicRupture/Setup/RockStress.h"
#include "TestHelper.h"
#include "WavePropagation/Setup/CellStresses.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <vector>

namespace seissol::unit_test {

namespace rockstresstest {

using Corners = std::array<Eigen::Vector3d, Cell::NumVertices>;

/// A cell on each side of a fault in the plane x = 0: the one on the plus side has it as its side
/// 0, the one on the minus side as its side 3, where it is `period` further along x.
class TwoCells : public geometry::MeshReader {
  public:
  static constexpr std::size_t PlusSide = 0;
  static constexpr std::size_t MinusSide = 3;

  explicit TwoCells(double period) {
    const Eigen::Vector3d shift(period, 0, 0);
    const Eigen::Vector3d a(0, 0, 0);
    const Eigen::Vector3d b(0, 2, 0);
    const Eigen::Vector3d c(0, 0.5, 2);
    corners = {Corners{a, b, c, Eigen::Vector3d(-1.5, 0.4, 0.3)},
               Corners{Eigen::Vector3d(1.2, 0.5, 0.7) + shift, a + shift, b + shift, c + shift}};
    for (std::size_t cell = 0; cell < corners.size(); ++cell) {
      Element element;
      element.localId = cell;
      element.globalId = cell;
      for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
        const auto& corner = corners[cell][i];
        element.vertices[i] = vertices_.size();
        vertices_.push_back(Vertex{.coords = {corner(0), corner(1), corner(2)}});
      }
      elements_.push_back(element);
    }
    Fault fault;
    fault.element = 0;
    fault.side = PlusSide;
    fault.globalId = 0;
    fault.neighborElement = 1;
    fault.neighborSide = MinusSide;
    fault.neighborGlobalId = 1;
    fault_.push_back(fault);
  }

  std::array<Corners, 2> corners;
};

/// The component `component` of the stress in the cell `cell`, which is linear in the place.
inline double stressIn(std::size_t cell, std::size_t component, const Eigen::Vector3d& place) {
  const auto factor = static_cast<double>(component + 1);
  return cell == 0 ? factor * (1 + place(0) + 2 * place(1) - place(2))
                   : place(1) - factor * (3 - 0.5 * place(0) + place(2));
}

/// The stress stressIn() as polynomials of the cells.
inline seissol::initializer::CellStresses stressesOf(const TwoCells& mesh) {
  constexpr std::uint32_t Order = 2;
  seissol::initializer::CellStresses stresses;
  stresses.order = Order;
  const auto [points, weights] = quadrature::simplexRule<Cell::Dim>(Order + 1);
  for (std::size_t cell = 0; cell < mesh.corners.size(); ++cell) {
    stresses.ids.push_back(cell);
    for (const auto& corner : mesh.corners[cell]) {
      stresses.corners.insert(stresses.corners.end(), corner.begin(), corner.end());
    }
    const geometry::AffineTransform transform(mesh.corners[cell]);
    for (std::size_t component = 0; component < seissol::initializer::CellStresses::Components;
         ++component) {
      std::vector<double> integrals(stresses.functions());
      std::vector<double> squares(stresses.functions());
      for (std::size_t i = 0; i < points.size(); ++i) {
        const Eigen::Vector3d reference(points[i].data());
        const basis_function::SampledBasisFunctions<double> basis(
            Order, reference(0), reference(1), reference(2));
        const double value = stressIn(cell, component, transform.refToSpace(reference));
        for (std::size_t function = 0; function < integrals.size(); ++function) {
          integrals[function] += weights[i] * basis.data()[function] * value;
          squares[function] += weights[i] * basis.data()[function] * basis.data()[function];
        }
      }
      for (std::size_t function = 0; function < integrals.size(); ++function) {
        stresses.coefficients.push_back(integrals[function] / squares[function]);
      }
    }
  }
  return stresses;
}

} // namespace rockstresstest

TEST_CASE("DR the initial stress of a fault is the mean of the rock on both sides" *
          doctest::test_suite("dr")) {
  using namespace rockstresstest;
  const auto directory = createTemporaryDirectory("seissolrockstress");
  const auto file = directory + "/stress.h5";
  // next to each other, and across the boundary of a periodic mesh
  for (const double period : {0.0, 10.0}) {
    CAPTURE(period);
    const TwoCells mesh(period);
    seissol::initializer::writeCellStresses(file,
                                            stressesOf(mesh),
                                            {.atRest = true, .time = 1, .remaining = 0},
                                            false,
                                            Mpi::mpi.comm());
    const dr::initializer::RockStress stress(file, mesh);
    for (const auto& place :
         {Eigen::Vector3d(0, 0, 0), Eigen::Vector3d(0, 0.9, 0.4), Eigen::Vector3d(0, 0.6, 1.3)}) {
      CAPTURE(place(1));
      const auto found = stress.at(0, place);
      const Eigen::Vector3d opposite = place + Eigen::Vector3d(period, 0, 0);
      for (std::size_t component = 0; component < found.size(); ++component) {
        CAPTURE(component);
        const double mean = (stressIn(0, component, place) + stressIn(1, component, opposite)) / 2;
        CHECK(found[component] == doctest::Approx(mean).epsilon(1e-10));
      }
    }
  }
  std::filesystem::remove_all(directory);
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_ROCKSTRESS_T_H_
