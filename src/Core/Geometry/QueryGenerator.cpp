// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "QueryGenerator.h"

#include "Core/Data/DataTable.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace seissol::initializer {

namespace {

/// Point sets that follow each other.
struct JoinedPointSets {
  std::vector<data::DataTable> parts;
  //! the first point of every part, and the number of points of all parts at the end
  std::vector<std::size_t> starts;

  /// The values of the points [first, first + count) in the column `name`, which all parts have.
  template <typename T>
  void read(const std::string& name, std::size_t first, std::size_t count, T* out) const {
    // the last part that starts at or before the point; parts without points start where the next
    // one does, and are skipped
    auto part = static_cast<std::size_t>(
        std::distance(starts.begin(), std::ranges::upper_bound(starts, first)) - 1);
    while (count > 0) {
      const auto inPart = std::min(count, starts[part + 1] - first);
      if (inPart > 0) {
        const auto& entries = parts[part].dataEntries();
        const auto entry =
            std::ranges::find_if(entries, [&](const auto& column) { return column.name == name; });
        assert(entry != entries.end());
        entry->template getValues<T>(first - starts[part], inPart, out);
      }
      first += inPart;
      out += inPart;
      count -= inPart;
      ++part;
    }
  }
};

} // namespace

data::DataTable joinPointSets(std::vector<data::DataTable> parts) {
  const auto joined = std::make_shared<JoinedPointSets>();
  joined->parts = std::move(parts);
  joined->starts.reserve(joined->parts.size() + 1);
  joined->starts.push_back(0);
  for (const auto& part : joined->parts) {
    joined->starts.push_back(joined->starts.back() + part.numPoints());
  }

  data::DataTable table(joined->starts.back());
  for (const std::string name : {"x", "y", "z"}) {
    table.bindComputedBatch<double>(
        name, [joined, name](std::size_t first, std::size_t count, double* out) {
          joined->read(name, first, count, out);
        });
  }
  table.bindComputedBatch<std::int32_t>(
      "group", [joined](std::size_t first, std::size_t count, std::int32_t* out) {
        joined->read("group", first, count, out);
      });
  return table;
}

} // namespace seissol::initializer
