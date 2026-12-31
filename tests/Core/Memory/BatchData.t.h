// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Memory/Batch/BatchData.h"

#include <array>
#include <cstddef>
#include <utility>
#include <vector>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/Table.h"
#endif

namespace seissol::unit_test::batchdata {

template <typename T>
struct OperandFamily {
  std::array<T, 2> members{};
  T& operator()(std::size_t member) { return members[member]; }
};

// NOLINTBEGIN(readability-identifier-naming)

// the operands of a kernel on a device as yateto declares them, one alone and a family of two: with
// a table of pointers, ...
struct KernelOfTables {
  double** field{nullptr};
  int extraOffset_field{0};
  OperandFamily<const double**> matrix;
  OperandFamily<int> extraOffset_matrix;
};

// ... and by the number of the cell
struct KernelOfArrays {
  double* field{nullptr};
  std::size_t stride_field{0};
  int extraOffset_field{0};
  OperandFamily<const double*> matrix;
  OperandFamily<std::size_t> stride_matrix;
  OperandFamily<int> extraOffset_matrix;
};

// NOLINTEND(readability-identifier-naming)

template <typename KernelT>
KernelT bindTo(const recording::BatchData<double>& data) {
  KernelT krnl;
  SEISSOL_BIND_BATCH(krnl, field, data, 0);
  for (std::size_t i = 0; i < krnl.matrix.members.size(); ++i) {
    SEISSOL_BIND_BATCH(krnl, matrix, data, 3 + i, i);
  }
  return krnl;
}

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
    // e.g. the time derivatives of a cell that nobody reads
    CHECK(recording::commonDistance(std::vector<double*>{nullptr}) == 0);
    CHECK(recording::commonDistance(std::vector<double*>{nullptr, nullptr}) == 0);
  }
}

TEST_CASE("What a kernel takes of a batch" * doctest::test_suite("initializer")) {
  std::vector<double> storage(64);
  auto pointers = cellsAt(storage.data(), 7, 5);
  const recording::BatchData<double> data{
      .table = pointers.data(), .array = storage.data(), .distance = 7};

  SUBCASE("A table of pointers") {
    auto krnl = bindTo<KernelOfTables>(data);
    CHECK(krnl.field == pointers.data());
    CHECK(krnl.extraOffset_field == 0);
    for (std::size_t i = 0; i < krnl.matrix.members.size(); ++i) {
      CHECK(krnl.matrix(i) == pointers.data());
      CHECK(krnl.extraOffset_matrix(i) == 3 + i);
    }
  }

  SUBCASE("An array") {
    auto krnl = bindTo<KernelOfArrays>(data);
    for (std::size_t cell = 0; cell < pointers.size(); ++cell) {
      CHECK(krnl.field + cell * krnl.stride_field + krnl.extraOffset_field == pointers[cell]);
      for (std::size_t i = 0; i < krnl.matrix.members.size(); ++i) {
        CHECK(krnl.matrix(i) + cell * krnl.stride_matrix(i) + krnl.extraOffset_matrix(i) ==
              pointers[cell] + 3 + i);
      }
    }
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
