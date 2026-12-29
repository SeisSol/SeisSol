// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_CORE_GEOMETRY_QUERYGENERATOR_T_H_
#define SEISSOL_TESTS_CORE_GEOMETRY_QUERYGENERATOR_T_H_

#include <doctest.h>

#include "Core/Common/Constants.h"
#include "Core/Data/DataTable.h"
#include "Core/Geometry/QueryGenerator.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace seissol::unit_test {

TEST_CASE("Joined point sets follow each other" * doctest::test_suite("initializer")) {
  // the point i of the part p has the coordinates 100 p + 10 i + d and the group -(100 p + i)
  const std::vector<std::size_t> sizes{0, 3, 5, 0, 0, 1, 0};
  std::vector<data::DataTable> parts;
  std::vector<double> firstCoordinates;
  std::vector<std::int32_t> allGroups;
  for (std::size_t part = 0; part < sizes.size(); ++part) {
    data::DataTable table(sizes[part]);
    initializer::bindPointSet(
        table,
        [part](std::size_t first, std::size_t count, double* xyz) {
          for (std::size_t i = 0; i < count; ++i) {
            for (std::size_t k = 0; k < Cell::Dim; ++k) {
              xyz[i * Cell::Dim + k] = static_cast<double>(100 * part + 10 * (first + i) + k);
            }
          }
        },
        [part](std::size_t first, std::size_t count, std::int32_t* out) {
          for (std::size_t i = 0; i < count; ++i) {
            out[i] = -static_cast<std::int32_t>(100 * part + first + i);
          }
        });
    for (std::size_t i = 0; i < sizes[part]; ++i) {
      firstCoordinates.push_back(static_cast<double>(100 * part + 10 * i));
      allGroups.push_back(-static_cast<std::int32_t>(100 * part + i));
    }
    parts.push_back(std::move(table));
  }

  const auto joined = initializer::joinPointSets(std::move(parts));
  REQUIRE(joined.numPoints() == allGroups.size());
  REQUIRE(joined.dataEntries().size() == 4);
  for (const auto& entry : joined.dataEntries()) {
    CAPTURE(entry.name);
    for (std::size_t first = 0; first < allGroups.size(); ++first) {
      for (std::size_t count = 0; first + count <= allGroups.size(); ++count) {
        if (entry.name == "group") {
          std::vector<std::int32_t> groups(count);
          entry.getValues<std::int32_t>(first, count, groups.data());
          for (std::size_t i = 0; i < count; ++i) {
            REQUIRE(groups[i] == allGroups[first + i]);
          }
        } else {
          const auto dim = std::string("xyz").find(entry.name);
          REQUIRE(dim != std::string::npos);
          std::vector<double> coordinates(count);
          entry.getValues<double>(first, count, coordinates.data());
          for (std::size_t i = 0; i < count; ++i) {
            REQUIRE(coordinates[i] == firstCoordinates[first + i] + static_cast<double>(dim));
          }
        }
      }
    }
  }

  CHECK(initializer::joinPointSets({}).numPoints() == 0);
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_CORE_GEOMETRY_QUERYGENERATOR_T_H_
