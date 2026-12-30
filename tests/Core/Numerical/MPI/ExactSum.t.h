// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_CORE_NUMERICAL_MPI_EXACTSUM_T_H_
#define SEISSOL_TESTS_CORE_NUMERICAL_MPI_EXACTSUM_T_H_

#include <doctest.h>

#include "Core/Numerical/ExactSum.h"
#include "Core/Parallel/MPI.h"

#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace seissol::unit_test {

TEST_CASE("Exact sums over the ranks do not depend on the partition" * doctest::test_suite("mpi")) {
  const auto rank = static_cast<std::size_t>(Mpi::mpi.rank());
  const auto size = static_cast<std::size_t>(Mpi::mpi.size());

  // every rank knows all numbers, but adds only some of them; the last sum has a NaN on one rank
  constexpr std::size_t Count = 1000;
  const auto number = [](std::size_t i) {
    return std::ldexp(std::sin(static_cast<double>(i)), static_cast<int>(i * 7 % 200) - 100);
  };
  numerical::ExactSum all;
  numerical::ThreadSums cyclic(2);
  std::vector<numerical::ExactSum> first(1);
  for (std::size_t i = 0; i < Count; ++i) {
    all += number(i);
    if (i % size == rank) {
      cyclic.own()[0] += number(i);
    }
    if (rank == 0) {
      first[0] += number(i);
    }
  }
  if (rank + 1 == size) {
    cyclic.own()[1] += std::numeric_limits<double>::quiet_NaN();
  }

  const auto cyclicValues = numerical::sumOverRanks(cyclic);
  REQUIRE(cyclicValues.size() == 2);
  CHECK(cyclicValues[0] == all.value());
  CHECK(std::isnan(cyclicValues[1]));
  CHECK(numerical::sumOverRanks(first) == std::vector<double>{all.value()});
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_CORE_NUMERICAL_MPI_EXACTSUM_T_H_
