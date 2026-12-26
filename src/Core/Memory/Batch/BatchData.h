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

} // namespace seissol::recording

#endif // SEISSOL_SRC_CORE_MEMORY_BATCH_BATCHDATA_H_
