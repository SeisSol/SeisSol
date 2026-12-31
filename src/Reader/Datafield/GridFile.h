// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_READER_DATAFIELD_GRIDFILE_H_
#define SEISSOL_SRC_READER_DATAFIELD_GRIDFILE_H_

// A variable of a file as a grid reads it (AsagiLite.h), whatever the format of the file: HDF5,
// which NetCDF-4 is, or the classic format of NetCDF (NetcdfClassic.h). The handles of HDF5 stay
// in GridFile.cpp.

#include "Reader/Datafield/Grid.h"
#include "Reader/Datafield/Interpolation.h"

#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace seissol::reader::datafield {

/// What a file says of a dimension of a variable.
struct FileDimension {
  /// whether the dimension has a name: in HDF5, whether a dimension scale is attached to it
  bool scaled = false;
  /// its name, and the attributes of its coordinate variable
  GridAxisInfo info;
  /// the coordinates of its nodes, in the order of the file; empty where the file has none
  std::vector<double> coordinates;
  /// whether there is a coordinate variable that does not give a number per node
  bool unreadable = false;
};

/// A variable of a file, which stays open for as long as this lives.
class GridVariable {
  public:
  GridVariable() = default;
  virtual ~GridVariable() = default;
  GridVariable(const GridVariable&) = delete;
  GridVariable& operator=(const GridVariable&) = delete;
  GridVariable(GridVariable&&) = delete;
  GridVariable& operator=(GridVariable&&) = delete;

  /// The number of nodes along each dimension, the slowest first; empty for a single value.
  [[nodiscard]] const std::vector<std::size_t>& shape() const { return shape_; }

  /// What the numbers of an element are: nothing unless it is a floating-point number of 32 or 64
  /// bits, or a compound of such members, all of one size.
  [[nodiscard]] std::optional<ElementType> elementType() const { return elementType_; }

  /// The names of the members of a compound element, in their order; empty for a number.
  [[nodiscard]] const std::vector<std::string>& members() const { return members_; }

  /// Whether the file cannot say where the nodes of the variable are, since the variable is the
  /// scale of a dimension itself (HDF5).
  [[nodiscard]] virtual bool isScale() const = 0;

  /// What the file says of the dimension `index` of the shape.
  [[nodiscard]] virtual FileDimension dimension(std::size_t index) const = 0;

  /// Reads the elements of the nodes [first, first + count) of the slowest dimension into `values`,
  /// in the order of the file and the types of the machine, the members of a compound side by side.
  /// Returns false where the file does not give them.
  [[nodiscard]] virtual bool read(std::size_t first, std::size_t count, void* values) const = 0;

  protected:
  void describe(std::vector<std::size_t> shape,
                std::optional<ElementType> elementType,
                std::vector<std::string> members);

  private:
  std::vector<std::size_t> shape_;
  std::optional<ElementType> elementType_;
  std::vector<std::string> members_;
};

/// The variable `name` of the file `path`; null where it cannot be read, and then `problem`, if
/// given, says why. HDF5 prints nothing here.
[[nodiscard]] std::unique_ptr<GridVariable> openGridVariable(const std::string& path,
                                                             const std::string& name,
                                                             std::string* problem = nullptr);

} // namespace seissol::reader::datafield

#endif // SEISSOL_SRC_READER_DATAFIELD_GRIDFILE_H_
