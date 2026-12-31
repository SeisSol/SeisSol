// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_READER_FILE_HDF5READER_H_
#define SEISSOL_SRC_CORE_IO_READER_FILE_HDF5READER_H_

#include "Core/IO/Datatype/Datatype.h"
#include "Core/IO/Datatype/Inference.h"

#include <hdf5.h>
#include <memory>
#include <stack>
#include <string>
#include <vector>

namespace seissol::io::reader::file {
/// Reads an HDF5 file with all ranks of a communicator together, or on a process alone. Names are
/// looked up in the group opened last, or in the file; the rows of a dataset are split among the
/// ranks, in their order (see dataCount()).
class Hdf5Reader {
  public:
  explicit Hdf5Reader(MPI_Comm comm);
  /// Reads on this process alone, which may be one without MPI: all rows are its own, and it reads
  /// them with readRows().
  Hdf5Reader();
  void openFile(const std::string& name);
  void openGroup(const std::string& name);
  template <typename T>
  std::vector<T> readAttribute(
      const std::string& name,
      const std::shared_ptr<datatype::Datatype>& type = datatype::inferDatatype<T>()) {
    const auto count = attributeCount(name);
    std::vector<T> output(count);
    readAttributeRaw(output.data(), name, type);
    return output;
  }
  template <typename T>
  T readAttributeScalar(
      const std::string& name,
      const std::shared_ptr<datatype::Datatype>& type = datatype::inferDatatype<T>()) {
    T attr;
    readAttributeRaw(&attr, name, type);
    return attr;
  }
  //! @brief The value of an attribute that holds one string.
  std::string readAttributeString(const std::string& name);
  //! @brief Whether the open group or file carries the attribute @p name.
  bool hasAttribute(const std::string& name);
  /// The first extent of an attribute that is an array; a single value has none (see
  /// readAttributeScalar()).
  std::size_t attributeCount(const std::string& name);
  void readAttributeRaw(void* data,
                        const std::string& name,
                        const std::shared_ptr<datatype::Datatype>& type);
  template <typename T>
  std::vector<T> readData(
      const std::string& name,
      const std::shared_ptr<datatype::Datatype>& targetType = datatype::inferDatatype<T>()) {
    const auto count = dataCount(name);
    // dataCount counts rows, i.e. entries along the distributed first dimension; a row of a
    // multi-dimensional dataset holds more than one value
    std::vector<T> output(count * dataRowSize(name));
    readDataRaw(output.data(), name, count, targetType);
    return output;
  }
  //! @brief Whether the open group or file holds a group or a dataset @p name.
  bool hasEntry(const std::string& name);
  //! @brief Number of rows of a dataset that belong to this rank.
  std::size_t dataCount(const std::string& name);
  //! @brief Number of values per row, i.e. the product of all but the first dimension.
  std::size_t dataRowSize(const std::string& name);
  //! @brief The extents of one value of a dataset, outermost first, if its values are arrays;
  //! empty otherwise.
  std::vector<std::size_t> dataValueShape(const std::string& name);
  /// Reads `count` rows of a dataset into `data`, converted to `targetType`: those behind the rows
  /// that the ranks before this one read. Collective.
  void readDataRaw(void* data,
                   const std::string& name,
                   std::size_t count,
                   const std::shared_ptr<datatype::Datatype>& targetType);
  /// Reads the rows `rows` of a dataset, in this order; each rank on its own.
  template <typename T>
  std::vector<T> readRows(
      const std::string& name,
      const std::vector<std::size_t>& rows,
      const std::shared_ptr<datatype::Datatype>& targetType = datatype::inferDatatype<T>()) {
    std::vector<T> output(rows.size() * dataRowSize(name));
    readRowsRaw(output.data(), name, rows, targetType);
    return output;
  }
  void readRowsRaw(void* data,
                   const std::string& name,
                   const std::vector<std::size_t>& rows,
                   const std::shared_ptr<datatype::Datatype>& targetType);
  void closeGroup();
  void closeFile();

  void checkExistence(const std::string& name, const std::string& type);

  private:
  std::stack<hid_t> handles_;
  /// MPI_COMM_NULL without other processes
  MPI_Comm comm_;
};
} // namespace seissol::io::reader::file

#endif // SEISSOL_SRC_CORE_IO_READER_FILE_HDF5READER_H_
