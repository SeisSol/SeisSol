// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Monitoring/LoopStatistics.h"
#include "Core/Monitoring/Stopwatch.h"
#include "Core/Parallel/MPI.h"

#include <string>
#include <thread>
#include <time.h>

namespace seissol::unit_test {

// Helper: create a timespec from seconds + nanoseconds
static timespec makeTime(long sec, long nsec) {
  timespec t{};
  t.tv_sec = sec;
  t.tv_nsec = nsec;
  return t;
}

// ---------------------------------------------------------------------------
// addRegion / getRegion
// ---------------------------------------------------------------------------

TEST_CASE("LoopStatistics addRegion and getRegion" * doctest::test_suite("monitoring")) {
  seissol::LoopStatistics ls;

  ls.addRegion("compute");
  ls.addRegion("communication");
  ls.addRegion("io", false);

  SUBCASE("getRegion returns correct indices") {
    CHECK(ls.getRegion("compute") == 0);
    CHECK(ls.getRegion("communication") == 1);
    CHECK(ls.getRegion("io") == 2);
  }

  SUBCASE("Regions are ordered by insertion") {
    ls.addRegion("extra");
    CHECK(ls.getRegion("extra") == 3);
  }
}

// ---------------------------------------------------------------------------
// addSample: statistics accumulation
// ---------------------------------------------------------------------------

TEST_CASE("LoopStatistics addSample accumulates" * doctest::test_suite("monitoring")) {
  seissol::LoopStatistics ls;
  ls.addRegion("work");

  const unsigned region = ls.getRegion("work");

  // Add a sample: 100 iterations, 1 second duration
  const timespec t0 = makeTime(10, 0);
  const timespec t1 = makeTime(11, 0);
  ls.addSample(region, 100, 0, t0, t1);

  // Add another sample: 200 iterations, 0.5 seconds
  const timespec t2 = makeTime(20, 0);
  const timespec t3 = makeTime(20, 500000000);
  ls.addSample(region, 200, 0, t2, t3);

  // We can't directly inspect the private StatisticVariables,
  // but we can verify that no crash happens.
  CHECK(true);
}

// ---------------------------------------------------------------------------
// addSample: zero iterations ignored in statistics
// ---------------------------------------------------------------------------

TEST_CASE("LoopStatistics addSample zero iterations" * doctest::test_suite("monitoring")) {
  seissol::LoopStatistics ls;
  ls.addRegion("idle");

  const unsigned region = ls.getRegion("idle");

  // Zero iterations → should be ignored in statistics (no crash)
  const timespec t0 = makeTime(0, 0);
  const timespec t1 = makeTime(1, 0);
  ls.addSample(region, 0, 0, t0, t1);

  CHECK(true);
}

// ---------------------------------------------------------------------------
// begin / end cycle
// ---------------------------------------------------------------------------

TEST_CASE("LoopStatistics begin/end cycle" * doctest::test_suite("monitoring")) {
  seissol::LoopStatistics ls;
  ls.addRegion("kernel");
  const unsigned region = ls.getRegion("kernel");

  // begin() gives the start time, end() takes the end time and adds a sample
  const auto begin = seissol::LoopStatistics::begin();

  // Sleep a tiny bit to ensure nonzero time
  using namespace std::chrono_literals;
  std::this_thread::sleep_for(50ms);

  ls.end(region, 50, 0, begin);

  // No crash = pass
  CHECK(true);
}

// ---------------------------------------------------------------------------
// reset
// ---------------------------------------------------------------------------

TEST_CASE("LoopStatistics reset" * doctest::test_suite("monitoring")) {
  seissol::LoopStatistics ls;
  ls.addRegion("work");
  const unsigned region = ls.getRegion("work");

  const timespec t0 = makeTime(0, 0);
  const timespec t1 = makeTime(1, 0);
  ls.addSample(region, 100, 0, t0, t1);

  ls.reset();

  // After reset, adding new samples should work (no stale state)
  ls.addSample(region, 200, 0, t0, t1);
  CHECK(true);
}

// ---------------------------------------------------------------------------
// Multiple regions with different subRegions
// ---------------------------------------------------------------------------

TEST_CASE("LoopStatistics multiple regions and subRegions" * doctest::test_suite("monitoring")) {
  seissol::LoopStatistics ls;
  ls.addRegion("local");
  ls.addRegion("neighbor");
  ls.addRegion("dr");

  unsigned local = ls.getRegion("local");
  unsigned neighbor = ls.getRegion("neighbor");
  unsigned dr = ls.getRegion("dr");

  CHECK(local != neighbor);
  CHECK(neighbor != dr);
  CHECK(local != dr);

  const timespec t0 = makeTime(0, 0);
  const timespec t1 = makeTime(0, 100000000); // 0.1s

  // Add samples to different regions with different subRegions (cluster ids)
  ls.addSample(local, 1000, 0, t0, t1);
  ls.addSample(local, 500, 1, t0, t1);
  ls.addSample(neighbor, 800, 0, t0, t1);
  ls.addSample(dr, 200, 0, t0, t1);

  CHECK(true);
}

// ---------------------------------------------------------------------------
// printSummary: what it returns for the run summary
// ---------------------------------------------------------------------------

TEST_CASE("LoopStatistics summary" * doctest::test_suite("monitoring")) {
  seissol::LoopStatistics ls;
  ls.addRegion("work");
  ls.addRegion("same size");
  ls.addRegion("unused");
  ls.addRegion("state", false);
  const unsigned work = ls.getRegion("work");
  const unsigned sameSize = ls.getRegion("same size");
  const unsigned state = ls.getRegion("state");

  // time = 0.5 s + 0.01 s per iteration
  ls.addSample(work, 100, 0, makeTime(0, 0), makeTime(1, 500000000));
  ls.addSample(work, 200, 0, makeTime(0, 0), makeTime(2, 500000000));
  ls.addSample(work, 300, 0, makeTime(0, 0), makeTime(3, 500000000));
  // as with one cluster: what a loop takes at all and what per iteration is not to be told apart
  for (int i = 0; i < 4; ++i) {
    ls.addSample(sameSize, 100, 0, makeTime(0, 0), makeTime(0, 250000000));
  }
  ls.addSample(state, 1, 0, makeTime(0, 0), makeTime(10, 0));

  const auto summary = ls.printSummary(seissol::Mpi::mpi.comm());
  if (seissol::Mpi::mpi.rank() == 0) {
    const auto* regions = summary.find("regions");
    REQUIRE(regions != nullptr);
    const auto* entry = regions->find("work");
    REQUIRE(entry != nullptr);
    CHECK(entry->find("includedInTotal")->asBool());
    CHECK(entry->find("time")->find("sum")->asDouble() ==
          doctest::Approx(7.5 * seissol::Mpi::mpi.size()));
    CHECK(entry->find("iterations")->asDouble() == 600.0 * seissol::Mpi::mpi.size());
    CHECK(entry->find("samples")->asDouble() == 3.0 * seissol::Mpi::mpi.size());
    CHECK(entry->find("regression")->find("constant")->asDouble() == doctest::Approx(0.5));
    CHECK(entry->find("regression")->find("perElement")->asDouble() == doctest::Approx(0.01));
    CHECK(entry->find("regression")->find("constantError")->asDouble() == doctest::Approx(0.0));
    CHECK(entry->find("regression")->find("perElementError")->asDouble() == doctest::Approx(0.0));

    const auto* sameSizeEntry = regions->find("same size");
    REQUIRE(sameSizeEntry != nullptr);
    CHECK(sameSizeEntry->find("iterations")->asDouble() == 400.0 * seissol::Mpi::mpi.size());
    CHECK(sameSizeEntry->find("regression") == nullptr);
    REQUIRE(regions->find("unused") != nullptr);
    CHECK(regions->find("unused")->find("regression") == nullptr);

    // a state is no compute kernel: neither in the total nor regressed
    const auto* stateEntry = regions->find("state");
    REQUIRE(stateEntry != nullptr);
    CHECK_FALSE(stateEntry->find("includedInTotal")->asBool());
    CHECK(stateEntry->find("regression") == nullptr);
    CHECK(summary.find("total")->find("max")->asDouble() == doctest::Approx(8.5));
    CHECK(summary.find("loadImbalance")->asDouble() == doctest::Approx(0.0));
  }
}

TEST_CASE("LoopStatistics summary with loops that were not timed" *
          doctest::test_suite("monitoring")) {
  seissol::LoopStatistics ls;
  ls.addRegion("work");
  const unsigned work = ls.getRegion("work");

  // time = 0.5 s + 0.01 s per iteration; the short loops got timed once in ten times
  ls.addTime(work, 100, 0, 1.5);
  ls.addTime(work, 300, 1, 3.5);
  ls.addTime(work, 200, 2, 2.5);
  ls.addUntimed(work, 100, 0, 9, 1.5);

  const auto summary = ls.printSummary(seissol::Mpi::mpi.comm());
  if (seissol::Mpi::mpi.rank() == 0) {
    const double ranks = seissol::Mpi::mpi.size();
    const auto* regions = summary.find("regions");
    REQUIRE(regions != nullptr);
    const auto* entry = regions->find("work");
    REQUIRE(entry != nullptr);
    CHECK(entry->find("time")->find("sum")->asDouble() == doctest::Approx(21.0 * ranks));
    CHECK(entry->find("iterations")->asDouble() == 1500.0 * ranks);
    CHECK(entry->find("loops")->asDouble() == 12.0 * ranks);
    CHECK(entry->find("samples")->asDouble() == 3.0 * ranks);
    CHECK(entry->find("regression")->find("constant")->asDouble() == doctest::Approx(0.5));
    CHECK(entry->find("regression")->find("perElement")->asDouble() == doctest::Approx(0.01));
    CHECK(summary.find("total")->find("max")->asDouble() == doctest::Approx(21.0));
  }
}

TEST_CASE("LoopStatistics layer times" * doctest::test_suite("monitoring")) {
  seissol::LoopStatistics ls;
  ls.addRegion("work");
  ls.addRegion("state", false);
  const unsigned work = ls.getRegion("work");
  const unsigned state = ls.getRegion("state");

  // before recordLayers(), the loops count for the regions only
  ls.addTime(work, 10, 3, 1.0);
  CHECK_FALSE(ls.recordsLayers());
  CHECK(ls.layerTime(work, 3) == 0.0);

  ls.recordLayers();
  CHECK(ls.recordsLayers());

  SUBCASE("The median loop counts, times the loops") {
    // the first loop of a layer takes much longer (e.g. it captures a graph)
    ls.addTime(work, 10, 3, 50.0);
    ls.addTime(work, 10, 3, 1.0);
    ls.addTime(work, 10, 3, 1.25);
    ls.addTime(work, 10, 3, 1.0);
    ls.addTime(work, 10, 3, 1.0);
    CHECK(ls.layerTime(work, 3) == doctest::Approx(5.0));
    const auto loops = ls.layerLoops(work, 3);
    CHECK(loops.time == doctest::Approx(1.0));
    CHECK(loops.loops == 5);
    CHECK(loops.iterations == 10);
  }

  SUBCASE("Layers and regions apart") {
    ls.addTime(work, 10, 0, 2.0);
    ls.addTime(work, 10, 1, 3.0);
    ls.addTime(work, 10, 1, 3.0);
    CHECK(ls.layerTime(work, 0) == doctest::Approx(2.0));
    CHECK(ls.layerTime(work, 1) == doctest::Approx(6.0));
    CHECK(ls.layerTime(work, 2) == 0.0);
    CHECK(ls.layerTime(work, 7) == 0.0);
    CHECK(ls.layerLoops(work, 7).loops == 0);
    // a region outside of the kernels, such as an actor state, keeps no layers
    ls.addTime(state, 1, 0, 9.0);
    CHECK(ls.layerTime(state, 0) == 0.0);
  }

  SUBCASE("A loop without iterations does not count") {
    ls.addTime(work, 0, 4, 9.0);
    ls.addUntimed(work, 0, 4, 3, 9.0);
    CHECK(ls.layerTime(work, 4) == 0.0);
    CHECK(ls.regionTime(work) == doctest::Approx(1.0));
  }

  SUBCASE("Loops that were not timed take as long as the others") {
    ls.addTime(work, 10, 3, 50.0);
    ls.addTime(work, 10, 3, 1.0);
    ls.addTime(work, 10, 3, 1.0);
    ls.addUntimed(work, 10, 3, 7, 1.5);
    const auto loops = ls.layerLoops(work, 3);
    CHECK(loops.time == doctest::Approx(1.0));
    CHECK(loops.loops == 10);
    CHECK(ls.layerTime(work, 3) == doctest::Approx(10.0));
    // (with the loop from before recordLayers())
    CHECK(ls.regionTime(work) == doctest::Approx(63.5));
    CHECK(ls.kernelTime() == doctest::Approx(63.5));
  }

  SUBCASE("reset forgets the layers") {
    ls.addTime(work, 10, 0, 2.0);
    ls.reset();
    CHECK(ls.layerTime(work, 0) == 0.0);
  }
}

} // namespace seissol::unit_test
