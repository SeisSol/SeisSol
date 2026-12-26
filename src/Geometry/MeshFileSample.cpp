// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "MeshFileSample.h"

#include "Common/Constants.h"
#include "Geometry/PUMLReader.h"
#include "Initializer/Parameters/MeshParameters.h"

#include <Eigen/Core>
#include <PUML/Types.h>
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#ifdef USE_HDF
#include <hdf5.h>
#endif

namespace seissol::geometry {

#ifdef USE_HDF

namespace {

/// Rows read at a time of a dataset that is read as a whole: some tens of megabytes.
constexpr std::size_t RowsAtOnce = std::size_t{1} << 20;

/// The blocks the cells are spread over: each is a read of its own.
constexpr std::size_t Blocks = 1024;

/// The first cells of every group, so that a small one is not missed.
constexpr std::size_t PerGroup = 32;

/// A dataset of rows of numbers.
class Rows {
  public:
  Rows(hid_t file, const char* name) {
    if (H5Lexists(file, name, H5P_DEFAULT) <= 0) {
      return;
    }
    dataset_ = H5Dopen2(file, name, H5P_DEFAULT);
    if (dataset_ < 0) {
      return;
    }
    space_ = H5Dget_space(dataset_);
    const int dimensions = H5Sget_simple_extent_ndims(space_);
    if (dimensions == 1 || dimensions == 2) {
      std::array<hsize_t, 2> extent{0, 1};
      H5Sget_simple_extent_dims(space_, extent.data(), nullptr);
      dimensions_ = dimensions;
      count_ = extent[0];
      columns_ = extent[1];
    }
  }
  ~Rows() {
    if (space_ >= 0) {
      H5Sclose(space_);
    }
    if (dataset_ >= 0) {
      H5Dclose(dataset_);
    }
  }
  Rows(const Rows&) = delete;
  Rows& operator=(const Rows&) = delete;
  Rows(Rows&&) = delete;
  Rows& operator=(Rows&&) = delete;

  [[nodiscard]] std::size_t count() const { return count_; }
  [[nodiscard]] std::size_t columns() const { return columns_; }

  /// The first `columns` numbers of the rows [first, first + count), row by row.
  template <typename T>
  bool read(std::size_t first, std::size_t count, std::size_t columns, std::vector<T>& values) {
    values.resize(count * columns);
    if (count == 0) {
      return true;
    }
    const std::array<hsize_t, 2> start{first, 0};
    const std::array<hsize_t, 2> size{count, columns};
    const hid_t memory = H5Screate_simple(dimensions_, size.data(), nullptr);
    const bool done =
        memory >= 0 &&
        H5Sselect_hyperslab(space_, H5S_SELECT_SET, start.data(), nullptr, size.data(), nullptr) >=
            0 &&
        H5Dread(dataset_, nativeType(T{}), memory, space_, H5P_DEFAULT, values.data()) >= 0;
    if (memory >= 0) {
      H5Sclose(memory);
    }
    return done;
  }

  private:
  static hid_t nativeType(double /*tag*/) { return H5T_NATIVE_DOUBLE; }
  static hid_t nativeType(int /*tag*/) { return H5T_NATIVE_INT; }
  static hid_t nativeType(std::uint64_t /*tag*/) { return H5T_NATIVE_UINT64; }

  hid_t dataset_{-1};
  hid_t space_{-1};
  int dimensions_{0};
  std::size_t count_{0};
  std::size_t columns_{0};
};

/// The ranges [first, last) of cells to look at: `wanted` of the `count` ones, and the first ones
/// of every group, whose first cell `groups` has.
std::vector<std::pair<std::size_t, std::size_t>>
    rangesOf(std::size_t count, std::size_t wanted, const std::map<int, std::size_t>& groups) {
  if (count <= wanted) {
    return {{0, count}};
  }
  std::vector<std::pair<std::size_t, std::size_t>> ranges;
  const std::size_t blocks = std::min(Blocks, std::max<std::size_t>(wanted, 1));
  // no fewer cells than wanted, and fewer than there are
  const std::size_t size = std::max<std::size_t>((wanted + blocks - 1) / blocks, 1);
  for (std::size_t block = 0; block < blocks; ++block) {
    // the product fits: a mesh of 2^50 cells does not
    const std::size_t first = (count - size) * block / std::max<std::size_t>(blocks - 1, 1);
    ranges.emplace_back(first, first + size);
  }
  for (const auto& [group, first] : groups) {
    ranges.emplace_back(first, std::min(first + PerGroup, count));
  }
  // in the order of the file, each cell once
  std::sort(ranges.begin(), ranges.end());
  std::vector<std::pair<std::size_t, std::size_t>> apart;
  for (const auto& range : ranges) {
    if (!apart.empty() && range.first <= apart.back().second) {
      apart.back().second = std::max(apart.back().second, range.second);
    } else {
      apart.push_back(range);
    }
  }
  return apart;
}

std::optional<MeshFileSample>
    sampleOf(hid_t file, const initializer::parameters::MeshParameters& mesh, std::size_t wanted) {
  Rows connect(file, "/connect");
  Rows geometry(file, "/geometry");
  Rows group(file, "/group");
  if (connect.count() == 0 || connect.columns() < Cell::NumVertices || geometry.count() == 0 ||
      geometry.columns() != Cell::Dim || group.count() != connect.count() || group.columns() != 1) {
    return std::nullopt;
  }

  MeshFileSample sample;
  sample.cellCount = connect.count();

  // the groups, each with its first cell
  std::map<int, std::size_t> firstOf;
  std::vector<int> groups;
  for (std::size_t first = 0; first < group.count(); first += RowsAtOnce) {
    if (!group.read(first, std::min(RowsAtOnce, group.count() - first), 1, groups)) {
      return std::nullopt;
    }
    for (std::size_t i = 0; i < groups.size(); ++i) {
      // cells of a group mostly follow each other
      if (i == 0 || groups[i] != groups[i - 1]) {
        firstOf.emplace(groups[i], first + i);
      }
    }
  }
  for (const auto& [name, first] : firstOf) {
    sample.groups.push_back(name);
  }

  // the cells, and which vertices they have
  std::vector<std::array<std::uint64_t, Cell::NumVertices>> verticesOf;
  std::vector<std::uint64_t> wantedVertices;
  std::vector<std::uint64_t> rows;
  for (const auto& [first, last] : rangesOf(sample.cellCount, wanted, firstOf)) {
    if (!connect.read(first, last - first, Cell::NumVertices, rows) ||
        !group.read(first, last - first, 1, groups)) {
      return std::nullopt;
    }
    for (std::size_t i = 0; i < last - first; ++i) {
      MeshFileSample::SampledCell cell;
      cell.id = first + i;
      cell.group = groups[i];
      sample.cells.push_back(cell);
      auto& vertices = verticesOf.emplace_back();
      std::copy_n(rows.begin() + static_cast<std::ptrdiff_t>(i * Cell::NumVertices),
                  Cell::NumVertices,
                  vertices.begin());
      wantedVertices.insert(wantedVertices.end(), vertices.begin(), vertices.end());
    }
  }
  std::sort(wantedVertices.begin(), wantedVertices.end());
  wantedVertices.erase(std::unique(wantedVertices.begin(), wantedVertices.end()),
                       wantedVertices.end());
  if (wantedVertices.back() >= geometry.count()) {
    return std::nullopt;
  }

  // the vertices: the box around all of them, and those of the cells as the file has them
  sample.lower.fill(std::numeric_limits<double>::infinity());
  sample.upper.fill(-std::numeric_limits<double>::infinity());
  std::vector<MeshFileSample::Point> found(wantedVertices.size());
  std::vector<double> points;
  const auto placed = [&](const double* vertex) {
    const Eigen::Vector3d given(vertex[0], vertex[1], vertex[2]);
    return Eigen::Vector3d(mesh.scaling * (given + mesh.displacement));
  };
  std::size_t next = 0;
  for (std::size_t first = 0; first < geometry.count(); first += RowsAtOnce) {
    const std::size_t count = std::min(RowsAtOnce, geometry.count() - first);
    if (!geometry.read(first, count, Cell::Dim, points)) {
      return std::nullopt;
    }
    for (std::size_t i = 0; i < count; ++i) {
      const Eigen::Vector3d point = placed(points.data() + i * Cell::Dim);
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        sample.lower[d] = std::min(sample.lower[d], point[static_cast<Eigen::Index>(d)]);
        sample.upper[d] = std::max(sample.upper[d], point[static_cast<Eigen::Index>(d)]);
      }
    }
    for (; next < wantedVertices.size() && wantedVertices[next] < first + count; ++next) {
      std::copy_n(points.begin() +
                      static_cast<std::ptrdiff_t>((wantedVertices[next] - first) * Cell::Dim),
                  Cell::Dim,
                  found[next].begin());
    }
  }

  for (std::size_t i = 0; i < sample.cells.size(); ++i) {
    std::array<const double*, Cell::NumVertices> coords{};
    std::array<PUML::GlobalId, Cell::NumVertices> ids{};
    for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
      const auto at =
          std::lower_bound(wantedVertices.begin(), wantedVertices.end(), verticesOf[i][k]);
      coords[k] = found[static_cast<std::size_t>(at - wantedVertices.begin())].data();
      ids[k] = static_cast<PUML::GlobalId>(verticesOf[i][k]);
    }
    const auto order = canonicalVertexOrder(ids, coords);
    for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
      const Eigen::Vector3d point = placed(coords[order[k]]);
      sample.cells[i].vertices[k] = {point[0], point[1], point[2]};
    }
  }
  return sample;
}

} // namespace

std::optional<MeshFileSample> sampleMeshFile(const initializer::parameters::MeshParameters& mesh,
                                             std::size_t cells) {
  const hid_t file = H5Fopen(mesh.meshFileName.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  if (file < 0) {
    return std::nullopt;
  }
  auto sample = sampleOf(file, mesh, cells);
  H5Fclose(file);
  return sample;
}

#else

std::optional<MeshFileSample>
    sampleMeshFile(const initializer::parameters::MeshParameters& /*mesh*/, std::size_t /*cells*/) {
  return std::nullopt;
}

#endif

} // namespace seissol::geometry
