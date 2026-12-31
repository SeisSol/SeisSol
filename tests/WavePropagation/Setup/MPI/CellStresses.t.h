// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/Constants.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Quadrature.h"
#include "Core/Parallel/MPI.h"
#include "TestHelper.h"
#include "WavePropagation/Setup/CellStresses.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <mpi.h>
#include <string>
#include <vector>

namespace seissol::unit_test {

namespace cellstressestest {

constexpr std::size_t CellsPerRank = 5;
constexpr std::size_t Order = 3;

/// The corners of the cell with the id `id`, which are different for each.
inline std::array<Eigen::Vector3d, Cell::NumVertices> cornersOf(std::size_t id) {
  const auto shift = static_cast<double>(id);
  return {Eigen::Vector3d(2 * shift, 0.1 * shift, 0),
          Eigen::Vector3d(2 * shift + 1, 0, 0.1),
          Eigen::Vector3d(2 * shift, 1.5, 0.2 * shift),
          Eigen::Vector3d(2 * shift + 0.3, 0.2, -1)};
}

inline Eigen::Vector3d centerOf(std::size_t id) {
  const auto corners = cornersOf(id);
  return (corners[0] + corners[1] + corners[2] + corners[3]) / 4;
}

/// The component `component` of a stress that is a polynomial of the second degree of the place,
/// so that a cell of the order Order holds it exactly.
inline double stressAt(const Eigen::Vector3d& place, std::size_t component) {
  const auto factor = static_cast<double>(component + 1);
  return factor * (1 + place(0) - 0.5 * place(2)) + place(1) * place(2) -
         0.25 * factor * place(0) * place(1);
}

/// The component that the pressure in the pores is of stressAt().
constexpr std::size_t PressureComponent = initializer::CellStresses::Components;

/// Appends the coefficients of the component `component` of stressAt() in the cell with the corners
/// `corners` to `coefficients`.
inline void append(const std::array<Eigen::Vector3d, Cell::NumVertices>& corners,
                   std::size_t component,
                   std::vector<double>& coefficients) {
  const geometry::AffineTransform transform(corners);
  std::vector<double> integrals(basis_function::basisFunctionsForOrder(Order));
  std::vector<double> squares(integrals.size());
  const auto [points, weights] = quadrature::simplexRule<Cell::Dim>(Order + 1);
  for (std::size_t i = 0; i < points.size(); ++i) {
    const Eigen::Vector3d reference(points[i].data());
    const basis_function::SampledBasisFunctions<double> basis(
        static_cast<std::uint32_t>(Order), reference(0), reference(1), reference(2));
    const double value = stressAt(transform.refToSpace(reference), component);
    for (std::size_t function = 0; function < integrals.size(); ++function) {
      integrals[function] += weights[i] * basis.data()[function] * value;
      squares[function] += weights[i] * basis.data()[function] * basis.data()[function];
    }
  }
  for (std::size_t function = 0; function < integrals.size(); ++function) {
    coefficients.push_back(integrals[function] / squares[function]);
  }
}

/// The stress stressAt() in the cells with the ids `ids`, with a pressure in the pores if
/// `effective`.
inline initializer::CellStresses stressesOf(const std::vector<std::size_t>& ids, bool effective) {
  initializer::CellStresses stresses;
  stresses.order = Order;
  stresses.effective = effective;
  for (const auto id : ids) {
    stresses.ids.push_back(id);
    const auto corners = cornersOf(id);
    for (const auto& corner : corners) {
      stresses.corners.insert(stresses.corners.end(), corner.begin(), corner.end());
    }
    for (std::size_t component = 0; component < initializer::CellStresses::Components;
         ++component) {
      append(corners, component, stresses.coefficients);
    }
    if (effective) {
      append(corners, PressureComponent, stresses.pressure);
    }
  }
  return stresses;
}

/// Checks that `found` has the stress stressAt() of the cells with the ids `ids`, up to the
/// relative tolerance `tolerance`.
inline void check(const initializer::CellStresses& found,
                  const std::vector<std::size_t>& ids,
                  bool effective,
                  double tolerance) {
  CHECK(found.order == Order);
  CHECK(found.effective == effective);
  CHECK(found.ids == ids);
  for (std::size_t cell = 0; cell < ids.size(); ++cell) {
    CAPTURE(ids[cell]);
    const auto corners = cornersOf(ids[cell]);
    // (a corner, and points inside)
    for (const auto& place :
         {corners[2],
          centerOf(ids[cell]),
          Eigen::Vector3d(0.7 * corners[0] + 0.2 * corners[1] + 0.1 * corners[3])}) {
      const auto stress = found.at(cell, place);
      for (std::size_t component = 0; component < stress.size(); ++component) {
        CAPTURE(component);
        CHECK(stress[component] == doctest::Approx(stressAt(place, component)).epsilon(tolerance));
      }
      const double pressure = effective ? stressAt(place, PressureComponent) : 0.0;
      CHECK(found.pressureAt(cell, place) == doctest::Approx(pressure).epsilon(tolerance));
    }
  }
}

} // namespace cellstressestest

TEST_CASE("The stress in cells goes through a file, whatever ranks take which cells" *
          doctest::test_suite("mpi")) {
  using namespace cellstressestest;
  const auto rank = static_cast<std::size_t>(Mpi::mpi.rank());
  const auto size = static_cast<std::size_t>(Mpi::mpi.size());
  const auto cellCount = CellsPerRank * size;

  std::string dir;
  if (rank == 0) {
    dir = createTemporaryDirectory("seissolstress");
  }
  Mpi::mpi.broadcastContainer(dir, 0);

  // the cells of a rank as a partition leaves them, in no order
  std::vector<std::size_t> written;
  for (std::size_t id = cellCount - 1 - rank; id < cellCount; id -= size) {
    written.push_back(id);
  }
  REQUIRE(written.size() == CellsPerRank);

  // the ones that another partition gives it, with those next to it, which others take as well;
  // the last rank takes none
  std::vector<std::size_t> read;
  if (rank + 1 < size || size == 1) {
    for (std::size_t i = 0; i <= CellsPerRank; ++i) {
      read.push_back((rank * CellsPerRank + i) % cellCount);
    }
  }
  // and some that a rank reads on its own, in no order either
  const std::vector<std::size_t> chosen{cellCount - 1, rank, rank + 1, rank + 2, 0};
  const auto centersOf = [](const std::vector<std::size_t>& ids) {
    std::vector<Eigen::Vector3d> centers;
    centers.reserve(ids.size());
    for (const auto id : ids) {
      centers.push_back(centerOf(id));
    }
    return centers;
  };

  for (const bool single : {false, true}) {
    CAPTURE(single);
    const bool effective = !single;
    const double tolerance = single ? 1e-5 : 1e-11;
    const auto file = dir + (single ? "/single.h5" : "/double.h5");
    initializer::writeCellStresses(file,
                                   stressesOf(written, effective),
                                   {.atRest = true, .time = 12.5, .remaining = 3.0},
                                   single,
                                   Mpi::mpi.comm());
    check(initializer::readCellStresses(file, read, centersOf(read), Mpi::mpi.comm()),
          read,
          effective,
          tolerance);
    check(initializer::readCellStresses(file, chosen, centersOf(chosen), MPI_COMM_SELF),
          chosen,
          effective,
          tolerance);
  }

  Mpi::mpi.barrier();
  if (rank == 0) {
    std::filesystem::remove_all(dir);
  }
}

} // namespace seissol::unit_test
