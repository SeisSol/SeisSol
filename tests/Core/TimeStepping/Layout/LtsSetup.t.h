// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Core/TimeStepping/Layout/LtsSetup.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>

namespace seissol::unit_test {

constexpr std::array<BufferType, BufferCount> AllBufferTypes{BufferType::StepIntegrals,
                                                             BufferType::Derivatives,
                                                             BufferType::AccumulatedIntegrals,
                                                             BufferType::SubstepIntegrals};

struct CellSetup {
  std::array<FaceType, Cell::NumFaces> faceTypes{
      FaceType::Regular, FaceType::Regular, FaceType::Regular, FaceType::Regular};
  std::array<std::uint64_t, Cell::NumFaces> neighborClusters{};
  std::uint64_t clusterId{};
  // how many steps a cluster takes within one of the next larger one
  std::uint64_t rate{2};
};

inline auto derive(const CellSetup& setup) -> LtsSetup {
  CellLocalInformation primary{};
  primary.faceTypes = setup.faceTypes;
  SecondaryCellLocalInformation secondary{};
  secondary.clusterId = setup.clusterId;
  const initializer::ClusterLayout clusters({setup.rate}, 1.0, 5);
  return initializer::getLtsSetup(primary, secondary, setup.neighborClusters, clusters);
}

TEST_CASE("LtsSetup fields do not overlap" * doctest::test_suite("initializer")) {
  {
    const LtsSetup setup;
    CHECK_FALSE(setup.hasAnyBuffer());
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      CHECK(setup.neighborBuffer(face) == BufferType::StepIntegrals);
      CHECK_FALSE(setup.neighborGTSRelation(face));
      CHECK_FALSE(setup.faceBuffer(face).has_value());
    }
    CHECK(setup.substeps() == 1);
    CHECK(setup.neighborSubsteps() == 1);
  }

  // fill every field with one pattern of bits and then the other; if any two fields shared a bit,
  // at least one of the read-backs below would come out wrong
  for (const auto type : {BufferType::Derivatives, BufferType::AccumulatedIntegrals}) {
    CAPTURE(static_cast<int>(type));
    const std::uint32_t substeps = type == BufferType::Derivatives ? 2 : 3;
    const std::uint32_t neighborSubsteps = type == BufferType::Derivatives ? 3 : 2;
    LtsSetup setup;
    setup.setSubsteps(substeps);
    setup.setNeighborSubsteps(neighborSubsteps);
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      setup.setNeighborBuffer(face, type);
      setup.setNeighborGTSRelation(face, true);
      setup.setFaceBuffer(face, type);
    }

    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      CHECK(setup.neighborBuffer(face) == type);
      CHECK(setup.neighborGTSRelation(face));
      CHECK(setup.faceBuffer(face) == type);
    }
    CHECK(setup.hasBuffer(type));
    CHECK(setup.hasAnyBuffer());
    CHECK(setup.substeps() == substeps);
    CHECK(setup.neighborSubsteps() == neighborSubsteps);
  }
}

TEST_CASE("The cells whose time derivatives somebody reads" * doctest::test_suite("initializer")) {
  for (const auto type : AllBufferTypes) {
    CellLocalInformation cell{};
    cell.faceTypes.fill(FaceType::Regular);
    CHECK_FALSE(needsDerivatives(cell));
    cell.ltsSetup.setSubsteps(2);
    cell.ltsSetup.setFaceBuffer(2, type);
    CHECK(needsDerivatives(cell) ==
          (type == BufferType::Derivatives || type == BufferType::SubstepIntegrals));
    // the condition at the surface with gravity takes the derivatives themselves
    cell.faceTypes[1] = FaceType::FreeSurfaceGravity;
    CHECK(needsDerivatives(cell));
  }
}

TEST_CASE("LtsSetup finds the trace over a step of the cell" * doctest::test_suite("initializer")) {
  LtsSetup setup;
  setup.setNeighborBuffer(0, BufferType::StepIntegrals);
  setup.setNeighborBuffer(1, BufferType::AccumulatedIntegrals);
  setup.setNeighborBuffer(2, BufferType::SubstepIntegrals);
  setup.setNeighborBuffer(3, BufferType::Derivatives);
  setup.setNeighborSubsteps(MaxSubsteps);
  for (std::size_t substep = 0; substep < MaxSubsteps; ++substep) {
    // only a neighbor that writes one for each of the steps has more than one
    CHECK(setup.neighborTraceIndex(0, substep) == 0);
    CHECK(setup.neighborTraceIndex(1, substep) == 0);
    CHECK(setup.neighborTraceIndex(2, substep) == substep);
    CHECK(setup.neighborTraceIndex(3, substep) == 0);
  }
}

TEST_CASE("LtsSetup neighbor buffer types are per-face" * doctest::test_suite("initializer")) {
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    for (const auto type : AllBufferTypes) {
      CAPTURE(face);
      CAPTURE(static_cast<int>(type));

      LtsSetup setup;
      setup.setNeighborBuffer(face, type);

      for (std::size_t other = 0; other < Cell::NumFaces; ++other) {
        const auto expected = other == face ? type : BufferType::StepIntegrals;
        CHECK(setup.neighborBuffer(other) == expected);
      }

      // the neighbor field says nothing about what this cell stores
      CHECK_FALSE(setup.hasAnyBuffer());
    }
  }
}

TEST_CASE("LtsSetup overwrites a neighbor buffer type completely" *
          doctest::test_suite("initializer")) {
  // a set-without-clear would leave the bits of the previous type standing
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    for (const auto type : AllBufferTypes) {
      CAPTURE(face);
      CAPTURE(static_cast<int>(type));

      LtsSetup setup;
      setup.setNeighborBuffer(face, type);
      setup.setNeighborBuffer(face, BufferType::StepIntegrals);
      CHECK(setup.neighborBuffer(face) == BufferType::StepIntegrals);
    }
  }
}

TEST_CASE("LtsSetup face buffers are per-face" * doctest::test_suite("initializer")) {
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    for (const auto type : AllBufferTypes) {
      CAPTURE(face);
      CAPTURE(static_cast<int>(type));

      LtsSetup setup;
      setup.setFaceBuffer(face, type);
      for (std::size_t other = 0; other < Cell::NumFaces; ++other) {
        CHECK(setup.faceBuffer(other) == (other == face ? std::optional(type) : std::nullopt));
      }
      for (const auto other : AllBufferTypes) {
        CHECK(setup.hasBuffer(other) == (other == type));
      }
      CHECK(setup.hasAnyBuffer());
      // the face buffers say nothing about what the neighbors write
      for (std::size_t other = 0; other < Cell::NumFaces; ++other) {
        CHECK(setup.neighborBuffer(other) == BufferType::StepIntegrals);
      }

      // and a face that writes nothing clears all of its bits
      setup.setFaceBuffer(face, std::nullopt);
      CHECK_FALSE(setup.faceBuffer(face).has_value());
      CHECK_FALSE(setup.hasAnyBuffer());
    }
  }
}

TEST_CASE("LtsSetup survives the bitmap round trip" * doctest::test_suite("initializer")) {
  // the bitmap is what gets sent to the ghost layers via MPI
  LtsSetup setup;
  setup.setNeighborBuffer(0, BufferType::Derivatives);
  setup.setNeighborBuffer(1, BufferType::AccumulatedIntegrals);
  setup.setNeighborBuffer(2, BufferType::StepIntegrals);
  setup.setNeighborBuffer(3, BufferType::Derivatives);
  setup.setNeighborGTSRelation(1, true);
  setup.setNeighborGTSRelation(2, true);
  setup.setFaceBuffer(0, BufferType::AccumulatedIntegrals);
  setup.setFaceBuffer(1, BufferType::StepIntegrals);
  setup.setFaceBuffer(3, BufferType::Derivatives);
  setup.setSubsteps(4);
  setup.setNeighborSubsteps(3);

  const LtsSetup restored(setup.unwrap());

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    CHECK(restored.neighborBuffer(face) == setup.neighborBuffer(face));
    CHECK(restored.neighborGTSRelation(face) == setup.neighborGTSRelation(face));
    CHECK(restored.faceBuffer(face) == setup.faceBuffer(face));
  }
  CHECK_FALSE(restored.faceBuffer(2).has_value());
  CHECK(restored.substeps() == 4);
  CHECK(restored.neighborSubsteps() == 3);
}

TEST_CASE("LTS setup of a pure GTS cell" * doctest::test_suite("initializer")) {
  CellSetup input;
  input.clusterId = 3;
  input.neighborClusters = {3, 3, 3, 3};

  const auto setup = derive(input);

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    CHECK(setup.neighborBuffer(face) == BufferType::StepIntegrals);
    CHECK(setup.neighborGTSRelation(face));
    CHECK(setup.faceBuffer(face) == BufferType::StepIntegrals);
  }
  CHECK(setup.hasBuffer(BufferType::StepIntegrals));
  CHECK_FALSE(setup.hasBuffer(BufferType::AccumulatedIntegrals));
  CHECK_FALSE(setup.hasBuffer(BufferType::SubstepIntegrals));
  CHECK_FALSE(setup.hasBuffer(BufferType::Derivatives));
}

TEST_CASE("LTS setup next to a coarser cluster" * doctest::test_suite("initializer")) {
  CellSetup input;
  input.clusterId = 2;
  input.neighborClusters = {2, 3, 2, 2};

  const auto setup = derive(input);

  // the coarser neighbor has to hand us its integrals over each of our steps, and we accumulate for
  // it
  CHECK(setup.neighborBuffer(1) == BufferType::SubstepIntegrals);
  CHECK(setup.neighborSubsteps() == 2);
  CHECK_FALSE(setup.neighborGTSRelation(1));
  CHECK(setup.faceBuffer(1) == BufferType::AccumulatedIntegrals);

  for (const auto face : std::array<std::size_t, 3>{0, 2, 3}) {
    CHECK(setup.neighborBuffer(face) == BufferType::StepIntegrals);
    CHECK(setup.neighborGTSRelation(face));
    CHECK(setup.faceBuffer(face) == BufferType::StepIntegrals);
  }

  // accumulating for one neighbor must not force derivatives on everyone else
  CHECK_FALSE(setup.hasBuffer(BufferType::Derivatives));
  CHECK_FALSE(setup.hasBuffer(BufferType::SubstepIntegrals));
  CHECK(setup.substeps() == 1);
}

TEST_CASE("LTS setup next to a finer cluster" * doctest::test_suite("initializer")) {
  CellSetup input;
  input.clusterId = 4;
  input.neighborClusters = {3, 4, 4, 4};

  const auto setup = derive(input);

  CHECK(setup.neighborBuffer(0) == BufferType::AccumulatedIntegrals);
  CHECK_FALSE(setup.neighborGTSRelation(0));
  CHECK(setup.faceBuffer(0) == BufferType::SubstepIntegrals);
  CHECK(setup.substeps() == 2);
  CHECK(setup.neighborSubsteps() == 1);
  CHECK(setup.hasBuffer(BufferType::StepIntegrals));
  CHECK_FALSE(setup.hasBuffer(BufferType::AccumulatedIntegrals));
  CHECK_FALSE(setup.hasBuffer(BufferType::Derivatives));
}

TEST_CASE("LTS setup by the number of the steps of the finer cluster" *
          doctest::test_suite("initializer")) {
  for (const std::uint64_t rate : {2, 3, 4, 5, 8}) {
    CAPTURE(rate);
    CellSetup input;
    input.rate = rate;
    input.clusterId = 2;
    input.neighborClusters = {1, 2, 3, 2};

    const auto setup = derive(input);

    // the traces of the time derivatives take less memory than those of many integrals
    const bool apart = rate <= MaxSubsteps;
    const auto type = apart ? BufferType::SubstepIntegrals : BufferType::Derivatives;
    CHECK(setup.faceBuffer(0) == type);
    CHECK(setup.neighborBuffer(2) == type);
    CHECK(setup.substeps() == (apart ? rate : 1));
    CHECK(setup.neighborSubsteps() == (apart ? rate : 1));

    CHECK(setup.neighborBuffer(0) == BufferType::AccumulatedIntegrals);
    CHECK(setup.faceBuffer(2) == BufferType::AccumulatedIntegrals);
  }
}

TEST_CASE("LTS setup with all three storage types" * doctest::test_suite("initializer")) {
  CellSetup input;
  input.clusterId = 3;
  input.neighborClusters = {2, 3, 4, 3};

  const auto setup = derive(input);

  CHECK(setup.neighborBuffer(0) == BufferType::AccumulatedIntegrals);
  CHECK(setup.neighborBuffer(1) == BufferType::StepIntegrals);
  CHECK(setup.neighborBuffer(2) == BufferType::SubstepIntegrals);
  CHECK(setup.neighborBuffer(3) == BufferType::StepIntegrals);

  CHECK(setup.faceBuffer(0) == BufferType::SubstepIntegrals);
  CHECK(setup.faceBuffer(1) == BufferType::StepIntegrals);
  CHECK(setup.faceBuffer(2) == BufferType::AccumulatedIntegrals);
  CHECK(setup.faceBuffer(3) == BufferType::StepIntegrals);
}

TEST_CASE("LTS setup ignores external boundary faces" * doctest::test_suite("initializer")) {
  CellSetup input;
  input.clusterId = 1;
  input.neighborClusters = {1, 1, 1, 1};
  input.faceTypes = {
      FaceType::FreeSurface, FaceType::Regular, FaceType::Dirichlet, FaceType::Outflow};

  const auto setup = derive(input);

  CHECK(setup.neighborBuffer(1) == BufferType::StepIntegrals);
  CHECK(setup.neighborGTSRelation(1));

  // boundary faces do not run the neighbor kernel, so they request nothing, and nothing reads
  // what the cell would write there
  for (const auto face : std::array<std::size_t, 3>{0, 2, 3}) {
    CHECK_FALSE(setup.neighborGTSRelation(face));
    CHECK_FALSE(setup.faceBuffer(face).has_value());
  }
  CHECK(setup.hasBuffer(BufferType::StepIntegrals));
  CHECK_FALSE(setup.hasBuffer(BufferType::Derivatives));
  CHECK_FALSE(setup.hasBuffer(BufferType::AccumulatedIntegrals));
}

TEST_CASE("LTS setup of a dynamic rupture face" * doctest::test_suite("initializer")) {
  CellSetup input;
  input.clusterId = 2;
  input.neighborClusters = {2, 2, 2, 2};
  input.faceTypes = {
      FaceType::DynamicRupture, FaceType::Regular, FaceType::Regular, FaceType::Regular};

  const auto setup = derive(input);

  CHECK(setup.neighborBuffer(0) == BufferType::Derivatives);
  CHECK(setup.neighborGTSRelation(0));
  CHECK(setup.faceBuffer(0) == BufferType::Derivatives);
  CHECK(setup.hasBuffer(BufferType::StepIntegrals));
  CHECK_FALSE(setup.hasBuffer(BufferType::AccumulatedIntegrals));
}

TEST_CASE("LTS setup requests only what the neighbor writes" * doctest::test_suite("initializer")) {
  // what we read from a face neighbor, that neighbor has to write on the face (checked across MPI
  // boundaries when the buffers are set up, see checkCrossing)
  constexpr std::array<std::uint64_t, 3> Clusters{1, 2, 3};

  for (const std::uint64_t rate : {2, 3, 5}) {
    for (const auto ownCluster : Clusters) {
      for (const auto neighborCluster : Clusters) {
        CAPTURE(rate);
        CAPTURE(ownCluster);
        CAPTURE(neighborCluster);

        CellSetup own;
        own.rate = rate;
        own.clusterId = ownCluster;
        own.neighborClusters.fill(neighborCluster);

        CellSetup neighbor;
        neighbor.rate = rate;
        neighbor.clusterId = neighborCluster;
        neighbor.neighborClusters.fill(ownCluster);

        const auto ownSetup = derive(own);
        const auto neighborSetup = derive(neighbor);

        CHECK(ownSetup.hasAnyBuffer());
        CHECK(neighborSetup.substeps() == ownSetup.neighborSubsteps());
        for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
          CHECK(neighborSetup.faceBuffer(face) == ownSetup.neighborBuffer(face));
        }
      }
    }
  }
}

TEST_CASE("LTS setup serves a GTS and a coarser neighbor at once" *
          doctest::test_suite("initializer")) {
  // a cell writes on each face what the neighbor there reads, so a cell that accumulates for a
  // coarser cluster still writes the trace of its step for a neighbor at its own
  CellSetup own;
  own.clusterId = 2;
  own.neighborClusters = {2, 2, 2, 2};

  CellSetup neighbor;
  neighbor.clusterId = 2;
  neighbor.neighborClusters = {2, 3, 2, 2};

  const auto ownSetup = derive(own);
  const auto neighborSetup = derive(neighbor);

  CHECK(ownSetup.neighborBuffer(0) == BufferType::StepIntegrals);
  CHECK(neighborSetup.faceBuffer(0) == BufferType::StepIntegrals);
  CHECK(neighborSetup.faceBuffer(1) == BufferType::AccumulatedIntegrals);
}

} // namespace seissol::unit_test
