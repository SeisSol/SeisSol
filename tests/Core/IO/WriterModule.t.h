// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/IO/Writer/Module/WriterModule.h"

#include <vector>

namespace seissol::unit_test {

TEST_CASE("IO/WriterModule: a restart resumes the output numbering" * doctest::test_suite("io")) {
  using seissol::io::writer::module::outputCountBefore;

  // a run that starts over writes output 0 first
  CHECK(outputCountBefore(0.0, 0.5) == 0);

  // one resuming from a checkpoint continues behind what the run it continues already wrote,
  // the output at the checkpoint time included
  CHECK(outputCountBefore(0.5, 0.5) == 2);
  CHECK(outputCountBefore(2.0, 0.5) == 5);

  // a checkpoint that does not sit on an output time belongs behind the last one before it
  CHECK(outputCountBefore(2.4, 0.5) == 5);
  CHECK(outputCountBefore(2.6, 0.5) == 6);

  // a checkpoint time that should sit on an output may arrive a rounding error below it, and
  // still belongs behind that output rather than in front of it
  CHECK(outputCountBefore(2.0 - 1e-13, 0.5) == 5);

  // an interval that never fires leaves the numbering alone
  CHECK(outputCountBefore(2.0, 0.0) == 0);
}

TEST_CASE("IO/WriterModule: a restart counts the outputs besides those of the interval" *
          doctest::test_suite("io")) {
  using seissol::io::writer::module::outputCountBefore;

  // 0, 0.2, 0.5, 0.7, 1, 1.5, ...
  const std::vector<double> times{0.7, 0.2};
  CHECK(outputCountBefore(0.0, 0.5, times) == 0);
  CHECK(outputCountBefore(0.1, 0.5, times) == 1);
  CHECK(outputCountBefore(0.2, 0.5, times) == 2);
  CHECK(outputCountBefore(0.2 - 1e-13, 0.5, times) == 2);
  CHECK(outputCountBefore(0.6, 0.5, times) == 3);
  CHECK(outputCountBefore(2.0, 0.5, times) == 7);

  // a time that coincides with one of the interval, or with another one, counts once
  CHECK(outputCountBefore(1.0, 0.1, {0.3, 0.25, 0.25, 0.0}) == 12);

  // without an interval in reach, only the start and the times themselves
  CHECK(outputCountBefore(2.0, 1e100, {0.2, 0.7, 2.5}) == 3);
}

} // namespace seissol::unit_test
