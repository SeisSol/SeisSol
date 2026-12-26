// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_MEMORY_BATCH_BATCHDATA_H_
#define SEISSOL_SRC_CORE_MEMORY_BATCH_BATCHDATA_H_

#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <utils/logger.h>
#include <vector>

namespace seissol::recording {

/// Where a kernel on the device finds a variable of the cells of a batch: in a table with a pointer
/// for every cell, and in an array, if the cells have it one after the other. All cells of a layer
/// have so what they hold themselves.
template <typename DataType>
struct BatchData {
  DataType** table{nullptr};
  /// the variable of the first cell; null if the cells do not have it one after the other
  DataType* array{nullptr};
  /// from the variable of a cell to that of the next one, in entries
  std::size_t distance{0};
  /// the variable of the first cell, wherever those of the others are
  DataType* first{nullptr};
  /// how many cells the batch has; 0 where that is not known here
  std::size_t size{0};

  /// The array, for a kernel that takes no table.
  [[nodiscard]] DataType* requireArray() const {
    if (array == nullptr) {
      logError()
          << "A kernel finds the data of the cells of a batch by the number of the cell, but "
             "they do not lie one after the other.";
    }
    return array;
  }
};

/// The distance at which the pointers of a batch follow each other, in entries; 0 if they do not
/// all follow at the same one.
template <typename DataType>
std::size_t commonDistance(const std::vector<DataType*>& pointers) {
  const auto address = [&](std::size_t i) { return reinterpret_cast<std::uintptr_t>(pointers[i]); };
  if (pointers.size() < 2) {
    // for a single cell, any distance does
    return pointers.size();
  }
  const auto distance = address(1) - address(0);
  if (address(1) <= address(0) || distance % sizeof(DataType) != 0) {
    return 0;
  }
  for (std::size_t i = 2; i < pointers.size(); ++i) {
    if (address(i) - address(i - 1) != distance) {
      return 0;
    }
  }
  return distance / sizeof(DataType);
}

// NOLINTBEGIN(bugprone-macro-parentheses)

// IMPORTANT: this macro names members of a kernel, which cannot be safeguarded by parentheses. The
// kernel has to depend on a template parameter.

/// Hands the operand `operand` of the device kernel `krnl` what the cells of a batch have in `data`
/// (a BatchData), from the entry `offset` on. The operand of a family takes its index at the end:
/// SEISSOL_BIND_BATCH(krnl, star, data, offset, dim).
///
/// A kernel takes a table of pointers, or, where the generator addresses what the cells of a layer
/// hold by the number of the cell (codegen/kernels/addressing.py), the array.
#define SEISSOL_BIND_BATCH(krnl, operand, data, offset, ...)                                       \
  do {                                                                                             \
    const auto& batchDataArg = (data);                                                             \
    auto& batchOperandArg = (krnl).operand __VA_OPT__((__VA_ARGS__));                              \
    if constexpr (requires { (krnl).stride_##operand; }) {                                         \
      batchOperandArg = batchDataArg.requireArray() + (offset);                                    \
      (krnl).stride_##operand __VA_OPT__((__VA_ARGS__)) = batchDataArg.distance;                   \
    } else {                                                                                       \
      batchOperandArg =                                                                            \
          const_cast<std::remove_reference_t<decltype(batchOperandArg)>>(batchDataArg.table);      \
      (krnl).extraOffset_##operand __VA_OPT__((__VA_ARGS__)) = (offset);                           \
    }                                                                                              \
  } while (false)

// NOLINTEND(bugprone-macro-parentheses)

} // namespace seissol::recording

#endif // SEISSOL_SRC_CORE_MEMORY_BATCH_BATCHDATA_H_
