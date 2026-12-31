// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "GridFile.h"

#include "Interpolation.h"
#include "NetcdfClassic.h"

#include <algorithm>
#include <cstddef>
#include <fstream>
#include <hdf5.h>
#include <hdf5_hl.h> // IWYU pragma: keep
#include <ios>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <sys/types.h>
#include <utility>
#include <vector>

namespace seissol::reader::datafield {

void GridVariable::describe(std::vector<std::size_t> shape,
                            std::optional<ElementType> elementType,
                            std::vector<std::string> members) {
  shape_ = std::move(shape);
  elementType_ = elementType;
  members_ = std::move(members);
}

namespace {

// ---------- HDF5 RAII ----------

template <herr_t (*Closer)(hid_t)>
class HidGuard {
  public:
  explicit HidGuard(hid_t id) noexcept : id_(id) {}
  ~HidGuard() noexcept {
    // a grid of a store that lives until the process ends outlives HDF5, which closes every handle
    // when it terminates: then there is nothing left to close
    if (id_ >= 0 && H5Iis_valid(id_) > 0) {
      Closer(id_);
    }
  }
  HidGuard(const HidGuard&) = delete;
  HidGuard& operator=(const HidGuard&) = delete;
  HidGuard(HidGuard&& other) noexcept : id_(std::exchange(other.id_, -1)) {}
  HidGuard& operator=(HidGuard&& other) noexcept {
    std::swap(id_, other.id_);
    return *this;
  }

  [[nodiscard]] hid_t id() const noexcept { return id_; }
  [[nodiscard]] bool ok() const noexcept { return id_ >= 0; }

  private:
  hid_t id_;
};

using FileGuard = HidGuard<H5Fclose>;
using DsetGuard = HidGuard<H5Dclose>;
using SpaceGuard = HidGuard<H5Sclose>;
using TypeGuard = HidGuard<H5Tclose>;

/// As long as this lives, HDF5 prints nothing where a call fails.
class QuietHdf5 {
  public:
  QuietHdf5() : known_(H5Eget_auto2(H5E_DEFAULT, &report_, &data_) >= 0) {
    if (known_) {
      H5Eset_auto2(H5E_DEFAULT, nullptr, nullptr);
    }
  }
  ~QuietHdf5() {
    if (known_) {
      H5Eset_auto2(H5E_DEFAULT, report_, data_);
    }
  }
  QuietHdf5(const QuietHdf5&) = delete;
  QuietHdf5& operator=(const QuietHdf5&) = delete;
  QuietHdf5(QuietHdf5&&) = delete;
  QuietHdf5& operator=(QuietHdf5&&) = delete;

  private:
  H5E_auto2_t report_{nullptr};
  void* data_{nullptr};
  bool known_;
};

/// The string attribute `name` of `object`, of fixed or variable length; empty where it has none.
std::string stringAttribute(hid_t object, const char* name) {
  if (H5Aexists(object, name) <= 0) {
    return {};
  }
  const hid_t attribute = H5Aopen(object, name, H5P_DEFAULT);
  if (attribute < 0) {
    return {};
  }
  std::string value;
  const TypeGuard type{H5Aget_type(attribute)};
  if (type.ok() && H5Tget_class(type.id()) == H5T_STRING) {
    // in the character set of the file, since HDF5 converts between none
    const TypeGuard memory{H5Tcopy(H5T_C_S1)};
    H5Tset_cset(memory.id(), H5Tget_cset(type.id()));
    if (H5Tis_variable_str(type.id()) > 0) {
      char* data = nullptr;
      H5Tset_size(memory.id(), H5T_VARIABLE);
      if (H5Aread(attribute, memory.id(), static_cast<void*>(&data)) >= 0 && data != nullptr) {
        value = data;
        H5free_memory(data);
      }
    } else {
      const std::size_t size = H5Tget_size(type.id());
      std::string buffer(size + 1, '\0');
      H5Tset_size(memory.id(), size + 1);
      if (H5Aread(attribute, memory.id(), buffer.data()) >= 0) {
        value = buffer.substr(0, buffer.find('\0'));
      }
    }
  }
  H5Aclose(attribute);
  return value;
}

/// The name of the first dimension scale into the string `op`.
herr_t collectFirstScale(hid_t /*did*/, unsigned /*dim*/, hid_t scaleId, void* op) noexcept {
  char buf[1024]{};
  const ssize_t n = H5Iget_name(scaleId, buf, sizeof(buf));
  if (n > 0) {
    *static_cast<std::string*>(op) = buf;
    return 1; // stop iteration
  }
  return 0;
}

/// The first `count` values of the coordinate variable `cdset`; nothing where it has fewer, or
/// cannot be read as numbers.
std::optional<std::vector<double>> readCoordinates(hid_t cdset, std::size_t count) {
  const SpaceGuard fspace{H5Dget_space(cdset)};
  if (!fspace.ok() || H5Sget_simple_extent_ndims(fspace.id()) != 1) {
    return std::nullopt;
  }
  hsize_t extent = 0;
  H5Sget_simple_extent_dims(fspace.id(), &extent, nullptr);
  const hsize_t start = 0;
  const auto wanted = static_cast<hsize_t>(count);
  if (extent < wanted) {
    return std::nullopt;
  }
  const SpaceGuard mspace{H5Screate_simple(1, &wanted, nullptr)};
  std::vector<double> values(count);
  if (!mspace.ok() ||
      H5Sselect_hyperslab(fspace.id(), H5S_SELECT_SET, &start, nullptr, &wanted, nullptr) < 0 ||
      H5Dread(cdset, H5T_NATIVE_DOUBLE, mspace.id(), fspace.id(), H5P_DEFAULT, values.data()) < 0) {
    return std::nullopt;
  }
  return values;
}

/// The data set of the variable `name` of `file`. netCDF-4 stores one that has the name of a
/// dimension, but not its coordinates, under another name: under its own lies the scale of the
/// dimension then.
hid_t openVariable(hid_t file, const std::string& name) {
  const auto group = name.rfind('/') + 1; // 0 without a group
  const std::string apart = name.substr(0, group) + "_nc4_non_coord_" + name.substr(group);
  if (H5Lexists(file, apart.c_str(), H5P_DEFAULT) > 0) {
    return H5Dopen2(file, apart.c_str(), H5P_DEFAULT);
  }
  return H5Dopen2(file, name.c_str(), H5P_DEFAULT);
}

/// A variable of an HDF5 file: a data set, whose dimensions the scales attached to it describe, as
/// netCDF-4 makes it.
class Hdf5Variable final : public GridVariable {
  public:
  Hdf5Variable(FileGuard file, DsetGuard dataset)
      : file_(std::move(file)), dataset_(std::move(dataset)) {
    const SpaceGuard space{H5Dget_space(dataset_.id())};
    std::vector<hsize_t> extents(
        static_cast<std::size_t>(std::max(H5Sget_simple_extent_ndims(space.id()), 0)));
    if (!extents.empty()) {
      H5Sget_simple_extent_dims(space.id(), extents.data(), nullptr);
    }
    std::vector<std::size_t> shape(extents.begin(), extents.end());

    // the size of a number, one for all members of a compound; 0 for what is no such element
    const TypeGuard type{H5Dget_type(dataset_.id())};
    const auto floating = [](hid_t number) {
      return H5Tget_class(number) == H5T_FLOAT ? H5Tget_size(number) : std::size_t{0};
    };
    std::size_t size = 0;
    std::vector<std::string> members;
    if (H5Tget_class(type.id()) == H5T_COMPOUND) {
      const auto count = static_cast<unsigned>(std::max(H5Tget_nmembers(type.id()), 0));
      for (unsigned m = 0; m < count; ++m) {
        const TypeGuard member{H5Tget_member_type(type.id(), m)};
        const std::size_t own = floating(member.id());
        size = m == 0 || size == own ? own : 0;
        char* name = H5Tget_member_name(type.id(), m);
        members.emplace_back(name);
        H5free_memory(name);
      }
    } else {
      size = floating(type.id());
    }
    std::optional<ElementType> element;
    if (size == sizeof(float)) {
      element = ElementType::Float;
    } else if (size == sizeof(double)) {
      element = ElementType::Double;
    }
    if (element.has_value()) {
      const hid_t number = *element == ElementType::Float ? H5T_NATIVE_FLOAT : H5T_NATIVE_DOUBLE;
      if (members.empty()) {
        memory_ = TypeGuard{H5Tcopy(number)};
      } else {
        // the members side by side, matched by name
        memory_ = TypeGuard{H5Tcreate(H5T_COMPOUND, members.size() * size)};
        for (std::size_t m = 0; m < members.size(); ++m) {
          H5Tinsert(memory_.id(), members[m].c_str(), m * size, number);
        }
      }
    }
    describe(std::move(shape), element, std::move(members));
  }

  // HDF5 attaches no scales to a scale, as which netCDF-4 stores a variable that has the name of
  // its first dimension
  [[nodiscard]] bool isScale() const override { return H5DSis_scale(dataset_.id()) > 0; }

  [[nodiscard]] FileDimension dimension(std::size_t index) const override {
    FileDimension found;
    std::string scale;
    H5DSiterate_scales(
        dataset_.id(), static_cast<unsigned>(index), nullptr, collectFirstScale, &scale);
    if (scale.empty()) {
      return found;
    }
    found.scaled = true;
    found.info.dimension = scale.size() > 1 && scale[0] == '/' ? scale.substr(1) : scale;
    const DsetGuard variable{H5Dopen2(file_.id(), scale.c_str(), H5P_DEFAULT)};
    if (!variable.ok()) {
      found.unreadable = true;
      return found;
    }
    // netCDF-4 gives a dimension without a coordinate variable a scale as well, whose values are
    // zeros and mean nothing; only its name tells it apart
    constexpr std::string_view Placeholder =
        "This is a netCDF dimension but not a netCDF variable.";
    if (stringAttribute(variable.id(), "NAME").starts_with(Placeholder)) {
      return found;
    }
    found.info.units = stringAttribute(variable.id(), "units");
    found.info.positive = stringAttribute(variable.id(), "positive");
    found.info.standardName = stringAttribute(variable.id(), "standard_name");
    if (auto coordinates = readCoordinates(variable.id(), shape()[index])) {
      found.coordinates = std::move(*coordinates);
    } else {
      found.unreadable = true;
    }
    return found;
  }

  [[nodiscard]] bool read(std::size_t first, std::size_t count, void* values) const override {
    if (!memory_.ok()) {
      return false;
    }
    if (count == shape().front()) {
      return H5Dread(dataset_.id(), memory_.id(), H5S_ALL, H5S_ALL, H5P_DEFAULT, values) >= 0;
    }
    std::vector<hsize_t> start(shape().size(), 0);
    std::vector<hsize_t> block(shape().begin(), shape().end());
    start.front() = first;
    block.front() = count;
    const SpaceGuard fileSpace{H5Dget_space(dataset_.id())};
    if (!fileSpace.ok() ||
        H5Sselect_hyperslab(
            fileSpace.id(), H5S_SELECT_SET, start.data(), nullptr, block.data(), nullptr) < 0) {
      return false;
    }
    const SpaceGuard memorySpace{
        H5Screate_simple(static_cast<int>(block.size()), block.data(), nullptr)};
    return memorySpace.ok() && H5Dread(dataset_.id(),
                                       memory_.id(),
                                       memorySpace.id(),
                                       fileSpace.id(),
                                       H5P_DEFAULT,
                                       values) >= 0;
  }

  private:
  FileGuard file_;
  DsetGuard dataset_;
  /// the type an element is read as, native; none where a grid cannot have it
  TypeGuard memory_{-1};
};

/// What HDF5 says where a call failed: the first of its messages, that of the place it failed at.
std::string hdf5Message() {
  std::string message;
  H5Ewalk2(
      H5E_DEFAULT,
      H5E_WALK_UPWARD,
      [](unsigned index, const H5E_error2_t* error, void* text) -> herr_t {
        if (index == 0 && error->desc != nullptr) {
          *static_cast<std::string*>(text) = error->desc;
        }
        return 0;
      },
      &message);
  return message;
}

/// The first bytes of the file `path`, as many as tell its format; nothing where it cannot be read.
std::optional<std::string> startOf(const std::string& path) {
  std::ifstream stream(path, std::ios::binary);
  if (!stream) {
    return std::nullopt;
  }
  std::string start(8, '\0');
  stream.read(start.data(), static_cast<std::streamsize>(start.size()));
  start.resize(static_cast<std::size_t>(stream.gcount()));
  return start;
}

} // namespace

std::unique_ptr<GridVariable>
    openGridVariable(const std::string& path, const std::string& name, std::string* problem) {
  const auto because = [&](const std::string& reason) {
    if (problem != nullptr) {
      *problem = reason;
    }
    return nullptr;
  };
  const auto start = startOf(path);
  if (!start.has_value()) {
    return because("there is no such file, or it cannot be read");
  }
  if (isClassicNetcdf(*start)) {
    try {
      return openClassicNetcdf(path, name);
    } catch (const std::runtime_error& error) {
      return because(error.what());
    }
  }
  const QuietHdf5 quiet;
  FileGuard file{H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT)};
  if (!file.ok()) {
    // (HDF5 also reads a file that starts otherwise, with a block of its user before)
    return because(*start == "\x89HDF\r\n\x1a\n"
                       ? "HDF5 cannot open the file (" + hdf5Message() + ")"
                       : "the file is neither HDF5, as NetCDF-4 is, nor in the classic format of "
                         "NetCDF");
  }
  DsetGuard dataset{openVariable(file.id(), name)};
  if (!dataset.ok()) {
    return because("the file has no variable " + name);
  }
  return std::make_unique<Hdf5Variable>(std::move(file), std::move(dataset));
}

} // namespace seissol::reader::datafield
