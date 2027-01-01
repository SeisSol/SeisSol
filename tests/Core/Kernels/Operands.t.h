// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/OperandOf.h"
#include "Core/Kernels/Operands.h"
#include "Core/Memory/Batch/BatchData.h"

#include <array>
#include <cstddef>
#include <utility>
#include <vector>
#include <yateto/KernelOperand.h>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Batch/Table.h"
#endif

// How the kernels get their operands (kernels::bindOperands), with kernels written by hand in the
// place of generated ones.

namespace seissol::unit_test {

namespace operandstest {

using yateto::Access;
using yateto::KernelOperand;

/// A configuration, as far as the operands of a kernel ask for one.
struct Handmade {
  static constexpr RealType Precision = RealType::F64;
};

// tensors as the generator writes them: one of its own, a family, and one with two indices
struct FieldTensor {
  static constexpr unsigned Size = 6;
  static constexpr unsigned size() { return Size; }
};
struct StarTensor {
  static constexpr unsigned Size[] = {2, 4, 3};
  static constexpr unsigned size(unsigned dim) { return Size[dim]; }
};
struct FluxTensor {
  static constexpr unsigned Size[] = {5, 5, 5, 5, 5, 5, 5, 5};
  static constexpr unsigned size(unsigned face, unsigned coefficient) {
    return Size[face + Cell::NumFaces * coefficient];
  }
};
struct TraceTensor {
  static constexpr unsigned Size[] = {5, 5, 5, 5};
  static constexpr unsigned size(unsigned face) { return Size[face]; }
};
struct IntervalTensor {
  static constexpr unsigned Size = 1;
  static constexpr unsigned size() { return Size; }
};

// (by configuration, as GeneratedCode/tensor.h has them)
template <typename Cfg>
using Field = FieldTensor;
template <typename Cfg>
using Star = StarTensor;
template <typename Cfg>
using Flux = FluxTensor;
template <typename Cfg>
using Trace = TraceTensor;
template <typename Cfg>
using Interval = IntervalTensor;

/// A kernel of the host.
struct HostKernel {
  std::array<const double*, 3> star{};
  double* field{nullptr};
  double interval{0};

  template <typename VisitorT>
  void visitOperands(VisitorT& visit) {
    visit(KernelOperand<FieldTensor, Access::Write>{}, field);
    visit(KernelOperand<IntervalTensor, Access::Value>{}, interval);
    for (unsigned dim = 0; dim < star.size(); ++dim) {
      visit(KernelOperand<StarTensor, Access::Read>{}, star[dim], dim);
    }
  }
};

/// One that takes the four faces of a cell at once.
struct FacesKernel {
  std::array<std::array<const double*, 2>, Cell::NumFaces> flux{};

  template <typename VisitorT>
  void visitOperands(VisitorT& visit) {
    for (unsigned face = 0; face < flux.size(); ++face) {
      for (unsigned coefficient = 0; coefficient < flux[face].size(); ++coefficient) {
        visit(
            KernelOperand<FluxTensor, Access::Read>{}, flux[face][coefficient], face, coefficient);
      }
    }
  }
};

/// What a storage holds of a cell.
struct Record {
  double before[3]{};
  double star[3][4]{};
  double flux[Cell::NumFaces][2][8]{};

  [[nodiscard]] const auto& at(kernels::OperandOf<Handmade, Star> /*operand*/,
                               std::size_t dim) const {
    return star[dim];
  }
  [[nodiscard]] const auto& at(kernels::OperandOf<Handmade, Flux> /*operand*/,
                               std::size_t face,
                               std::size_t coefficient) const {
    return flux[face][coefficient];
  }
};

/// The star matrices one after the other, in the reverse order and with a gap before each.
struct ReversedLayout {
  static std::size_t offsetOf(kernels::OperandOf<Handmade, Star> /*operand*/, std::size_t dim) {
    return 1 + (2 - dim) * 5;
  }
};

/// One of the device, which finds the star matrices through a table with a pointer for every cell,
/// and the field by the number of the cell.
struct BatchKernel {
  std::array<const double**, 3> star{};
  std::array<int, 3> starOffset{};
  double* field{nullptr};
  int fieldOffset{0};
  std::size_t fieldStride{0};
  double interval{0};
  std::size_t numElements{0};

  template <typename VisitorT>
  void visitOperands(VisitorT& visit) {
    visit(KernelOperand<FieldTensor, Access::Write>{},
          yateto::BatchMember<double*>{
              .data = field, .extraOffset = fieldOffset, .stride = &fieldStride, .slot = nullptr});
    visit(KernelOperand<IntervalTensor, Access::Value>{}, interval);
    for (unsigned dim = 0; dim < star.size(); ++dim) {
      visit(KernelOperand<StarTensor, Access::Read>{},
            yateto::BatchMember<const double**>{.data = star[dim],
                                                .extraOffset = starOffset[dim],
                                                .stride = nullptr,
                                                .slot = nullptr},
            dim);
    }
  }
};

#ifdef ACL_DEVICE
/// One of the device that takes the traces of the four faces of a cell at once.
struct BatchTracesKernel {
  std::array<const double**, Cell::NumFaces> trace{};
  std::array<int, Cell::NumFaces> traceOffset{};
  std::size_t numElements{0};

  template <typename VisitorT>
  void visitOperands(VisitorT& visit) {
    for (unsigned face = 0; face < trace.size(); ++face) {
      visit(KernelOperand<TraceTensor, Access::Read>{},
            yateto::BatchMember<const double**>{.data = trace[face],
                                                .extraOffset = traceOffset[face],
                                                .stride = nullptr,
                                                .slot = nullptr},
            face);
    }
  }
};

struct RecordTag {};
inline constexpr recording::BatchVariable<RecordTag> RecordVariable{};
struct FieldTag {};
inline constexpr recording::BatchVariable<FieldTag> FieldVariable{};
struct TraceTag {};
inline constexpr recording::BatchVariable<TraceTag> TraceVariable{};
#endif

} // namespace operandstest

TEST_CASE("A kernel takes its operands from the sources that have them" *
          doctest::test_suite("kernel")) {
  using namespace operandstest;
  const Record record{};
  std::array<double, FieldTensor::Size> field{};
  std::array<double, StarTensor::Size[0] + StarTensor::Size[1] + StarTensor::Size[2]> family{};

  const auto requireStar = [](const HostKernel& krnl, std::array<const double*, 3> expected) {
    for (std::size_t dim = 0; dim < expected.size(); ++dim) {
      CAPTURE(dim);
      CHECK(krnl.star[dim] == expected[dim]);
    }
  };
  // the operands that are the same in every case
  const auto common = [&](HostKernel& krnl, const auto&... sources) {
    kernels::bindOperands<Handmade>(
        krnl, kernels::operand<Field>(field.data()), kernels::operand<Interval>(0.25F), sources...);
    CHECK(krnl.field == field.data());
    CHECK(krnl.interval == 0.25);
  };

  HostKernel krnl{};
  SUBCASE("a record") {
    common(krnl, kernels::heldBy(record));
    requireStar(krnl, {record.star[0], record.star[1], record.star[2]});
  }
  SUBCASE("a family whose members lie one after the other") {
    common(krnl, kernels::operand<Star>(family.data()));
    requireStar(krnl, {family.data(), family.data() + 2, family.data() + 6});
  }
  SUBCASE("a pointer for every member") {
    const std::array<const double*, 3> pointers{record.star[2], family.data(), record.star[0]};
    common(krnl, kernels::operand<Star>(pointers));
    requireStar(krnl, pointers);
  }
  SUBCASE("an array for every member") {
    common(krnl, kernels::operand<Star>(record.star));
    requireStar(krnl, {record.star[0], record.star[1], record.star[2]});
  }
  SUBCASE("what a function makes of the index") {
    common(krnl, kernels::operand<Star>([&](std::size_t dim) { return record.star[2 - dim]; }));
    requireStar(krnl, {record.star[2], record.star[1], record.star[0]});
  }
  SUBCASE("a layout") {
    std::array<double, 15> laidOut{};
    common(krnl, kernels::laidOutAs<ReversedLayout>(laidOut.data()));
    requireStar(krnl, {&laidOut[11], &laidOut[6], &laidOut[1]});
  }
  SUBCASE("the first one that has it") {
    common(krnl, kernels::heldBy(record), kernels::operand<Star>(family.data()));
    requireStar(krnl, {record.star[0], record.star[1], record.star[2]});
    common(krnl, kernels::operand<Star>(family.data()), kernels::heldBy(record));
    requireStar(krnl, {family.data(), family.data() + 2, family.data() + 6});
  }
}

TEST_CASE("A record has an operand for the indices it asks for" * doctest::test_suite("kernel")) {
  using namespace operandstest;
  using StarOperand = KernelOperand<StarTensor, Access::Read>;
  using FluxOperand = KernelOperand<FluxTensor, Access::Read>;
  using FieldOperand = KernelOperand<FieldTensor, Access::Read>;

  using OfCell = decltype(kernels::heldBy(std::declval<const Record&>()));
  static_assert(OfCell::has<Handmade, StarOperand, std::size_t>());
  static_assert(OfCell::has<Handmade, FluxOperand, std::size_t, std::size_t>());
  static_assert(!OfCell::has<Handmade, FluxOperand, std::size_t>());
  static_assert(!OfCell::has<Handmade, FieldOperand>());

  // for a kernel of one face, whose operand has the index of the coefficient alone
  using OfFace = decltype(kernels::heldBy(std::declval<const Record&>(), 1));
  static_assert(OfFace::has<Handmade, FluxOperand, std::size_t>());
  static_assert(!OfFace::has<Handmade, StarOperand, std::size_t>());

  const Record record{};
  const auto ofFace = kernels::heldBy(record, 2);
  CHECK(ofFace.onHost<Handmade>(FluxOperand{}, std::size_t{1}) == record.flux[2][1]);

  FacesKernel krnl{};
  kernels::bindOperands<Handmade>(krnl, kernels::heldBy(record));
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    CHECK(krnl.flux[face][0] == record.flux[face][0]);
    CHECK(krnl.flux[face][1] == record.flux[face][1]);
  }
}

TEST_CASE("A kernel takes what a batch has through its table, or by the number of the cell" *
          doctest::test_suite("kernel")) {
  using namespace operandstest;
  constexpr std::size_t Distance = 14;
  constexpr std::size_t Cells = 5;
  std::vector<double> cells(Cells * Distance);
  std::array<double*, Cells> pointers{};
  for (std::size_t cell = 0; cell < Cells; ++cell) {
    pointers[cell] = &cells[cell * Distance];
  }
  const recording::BatchData<double> data{.table = pointers.data(),
                                          .array = cells.data(),
                                          .distance = Distance,
                                          .first = cells.data(),
                                          .size = pointers.size()};

  // the star matrices lie one after the other in what a cell has, and the field behind them
  BatchKernel krnl{};
  kernels::bindOperands<Handmade>(
      krnl,
      kernels::operand<Star>(data),
      kernels::operand<Field>(kernels::BatchPlace<double>{.data = data, .offset = 9}),
      kernels::operand<Interval>(0.25));
  for (const auto* star : krnl.star) {
    CHECK(star == const_cast<const double**>(pointers.data()));
  }
  CHECK(krnl.starOffset == std::array{0, 2, 6});
  for (std::size_t cell = 0; cell < pointers.size(); ++cell) {
    CHECK(krnl.field + cell * krnl.fieldStride + krnl.fieldOffset == pointers[cell] + 9);
  }
}

// (the tables of a batch are in the memory of the device)
#ifdef ACL_DEVICE
TEST_CASE("A kernel for a batch takes its operands from the variables of the batch" *
          doctest::test_suite("kernel")) {
  using namespace operandstest;
  constexpr std::size_t Cells = 3;
  std::vector<Record> records(5);
  // (the cells of a layer have their fields at one distance)
  constexpr std::size_t Distance = 8;
  std::vector<double> fields(Cells * Distance);

  // the first cell of the batch is neither the first of the records nor before the others
  const std::array<std::size_t, Cells> cells{3, 0, 4};
  std::vector<double*> recordsOfCells;
  std::vector<double*> fieldsOfCells;
  for (std::size_t i = 0; i < Cells; ++i) {
    recordsOfCells.push_back(reinterpret_cast<double*>(&records[cells[i]]));
    fieldsOfCells.push_back(&fields[i * Distance]);
  }
  recording::BatchTable batch;
  batch.set(RecordVariable, recordsOfCells);
  batch.set(FieldVariable, fieldsOfCells);
  auto* tableOfRecords = batch.get<double*>(RecordVariable)->getDeviceDataPtr();

  BatchKernel krnl{};
  kernels::bindOperandsBatched<Handmade>(krnl,
                                         batch,
                                         kernels::heldBy<Record>(RecordVariable),
                                         kernels::operand<Field>(FieldVariable),
                                         kernels::operand<Interval>(0.25));
  CHECK(krnl.numElements == Cells);
  CHECK(krnl.interval == 0.25);
  CHECK(krnl.field == fields.data());
  CHECK(krnl.fieldStride == Distance);
  for (std::size_t dim = 0; dim < krnl.star.size(); ++dim) {
    CAPTURE(dim);
    CHECK(krnl.star[dim] == const_cast<const double**>(tableOfRecords));
    // (the matrices are behind three other reals, and take four each)
    CHECK(krnl.starOffset[dim] == 3 + 4 * static_cast<int>(dim));
  }

  // from what else the caller has: a table of pointers, whose layout it states, and a function
  // that takes a member from another variable than the others
  kernels::bindOperandsBatched<Handmade>(krnl,
                                         batch,
                                         kernels::laidOutAs<ReversedLayout>(tableOfRecords),
                                         kernels::operand<Field>(FieldVariable),
                                         kernels::operand<Interval>(0.25));
  CHECK(krnl.starOffset == std::array{11, 6, 1});
  kernels::bindOperandsBatched<Handmade>(
      krnl,
      batch,
      kernels::operand<Star>([&](std::size_t dim) {
        return dim == 0 ? kernels::placeIn<Handmade>(batch, FieldVariable, 5)
                        : kernels::placeIn<Handmade>(batch, RecordVariable, dim);
      }),
      kernels::operand<Field>(FieldVariable),
      kernels::operand<Interval>(0.25));
  CHECK(krnl.star[0] ==
        const_cast<const double**>(batch.get<double*>(FieldVariable)->getDeviceDataPtr()));
  CHECK(krnl.star[1] == const_cast<const double**>(tableOfRecords));
  CHECK(krnl.starOffset == std::array{5, 1, 2});
}

TEST_CASE("A variable of a batch with an entry per face" * doctest::test_suite("kernel")) {
  using namespace operandstest;
  constexpr std::size_t Cells = 2;
  // the traces of a cell one after the other, and in the variable those of all cells for a face
  std::vector<double> traces(Cells * Cell::NumFaces);
  std::vector<double*> pointers;
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    for (std::size_t cell = 0; cell < Cells; ++cell) {
      pointers.push_back(&traces[cell * Cell::NumFaces + face]);
    }
  }
  recording::BatchTable batch;
  batch.set(TraceVariable, pointers);
  auto* table = batch.get<double*>(TraceVariable)->getDeviceDataPtr();

  BatchTracesKernel krnl{};
  kernels::bindOperandsBatched<Handmade>(
      krnl, batch, kernels::operand<Trace>(kernels::perFace(TraceVariable)));
  CHECK(krnl.numElements == Cells);
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    CAPTURE(face);
    CHECK(krnl.trace[face] == const_cast<const double**>(table + face * Cells));
    CHECK(krnl.traceOffset[face] == 0);
  }
}
#endif

} // namespace seissol::unit_test
