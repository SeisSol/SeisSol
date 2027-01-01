// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Memory/Batch/BatchData.h"

#include <cstddef>
#include <utility>
#include <vector>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/Table.h"
#endif

namespace seissol::unit_test::batchdata {

/// The first entry of `count` cells that lie `distance` entries apart.
inline std::vector<double*> cellsAt(double* first, std::size_t distance, std::size_t count) {
  std::vector<double*> pointers(count);
  for (std::size_t i = 0; i < count; ++i) {
    pointers[i] = first + i * distance;
  }
  return pointers;
}

TEST_CASE("The distance between the cells of a batch" * doctest::test_suite("initializer")) {
  std::vector<double> storage(64);

  SUBCASE("One after the other") {
    CHECK(recording::commonDistance(cellsAt(storage.data(), 7, 5)) == 7);
    CHECK(recording::commonDistance(cellsAt(storage.data(), 1, 2)) == 1);
  }

  SUBCASE("Out of order, or with a gap") {
    auto pointers = cellsAt(storage.data(), 7, 5);
    ++pointers[4];
    CHECK(recording::commonDistance(pointers) == 0);
    pointers = cellsAt(storage.data(), 7, 5);
    std::swap(pointers[1], pointers[2]);
    CHECK(recording::commonDistance(pointers) == 0);
    CHECK(recording::commonDistance(std::vector<double*>{storage.data() + 7, storage.data()}) == 0);
  }

  SUBCASE("All the same") {
    // e.g. the trace of zeros: a kernel cannot take a distance of zero
    CHECK(recording::commonDistance(cellsAt(storage.data(), 0, 3)) == 0);
  }

  SUBCASE("A single cell, or none") {
    CHECK(recording::commonDistance(cellsAt(storage.data(), 7, 1)) > 0);
    CHECK(recording::commonDistance(std::vector<double*>{}) == 0);
  }
}

#ifdef ACL_DEVICE
TEST_CASE("The table of a batch knows its array" * doctest::test_suite("initializer")) {
  std::vector<double> storage(64);

  auto pointers = cellsAt(storage.data(), 7, 5);
  recording::GenericTableEntry<double*> regular(pointers);
  CHECK(regular.getBatchData().table == regular.getDeviceDataPtr());
  CHECK(regular.getBatchData().array == storage.data());
  CHECK(regular.getBatchData().distance == 7);

  ++pointers[2];
  recording::GenericTableEntry<double*> irregular(pointers);
  CHECK(irregular.getBatchData().table == irregular.getDeviceDataPtr());
  CHECK(irregular.getBatchData().array == nullptr);
}
#endif

} // namespace seissol::unit_test::batchdata
