// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_WRITER_FILE_SHAREDHDF5FILE_H_
#define SEISSOL_SRC_CORE_IO_WRITER_FILE_SHAREDHDF5FILE_H_

#include "Core/IO/Datatype/Datatype.h"
#include "Core/IO/Datatype/Inference.h"

#include <cassert>
#include <cstddef>
#include <hdf5.h>
#include <memory>
#include <mpi.h>
#include <string>
#include <vector>

namespace seissol::io::writer::file {

/**
 * A new HDF5 file that the ranks write together at once, e.g. what a run found out about its cells
 * for a later one to read. (The outputs of a run, which go on while it computes, have their
 * Writer.) A call of HDF5 that fails ends the program. All functions are collective.
 */
class SharedHdf5File {
  public:
  /// Creates the file `name`, in place of one that is there; `content` says in errors what goes
  /// there.
  SharedHdf5File(std::string name, std::string content, MPI_Comm comm);
  ~SharedHdf5File();

  SharedHdf5File(const SharedHdf5File&) = delete;
  SharedHdf5File(SharedHdf5File&&) = delete;
  auto operator=(const SharedHdf5File&) = delete;
  auto operator=(SharedHdf5File&&) = delete;

  /// Writes the rows of this rank, of `rowSize` values each, to the dataset `dataset`, which holds
  /// those of one rank after the other; its values are of the type `storedType`.
  template <typename T>
  void writeRows(
      const std::string& dataset,
      const std::vector<T>& values,
      std::size_t rowSize = 1,
      const std::shared_ptr<datatype::Datatype>& storedType = datatype::inferDatatype<T>()) {
    assert(rowSize > 0 && values.size() % rowSize == 0);
    writeRowsRaw(dataset,
                 values.data(),
                 values.size() / rowSize,
                 rowSize,
                 datatype::inferDatatype<T>(),
                 storedType);
  }

  /// Writes the attribute `attribute` of the file, the same value on all ranks.
  template <typename T>
  void writeAttribute(const std::string& attribute, const T& value) {
    writeAttributeRaw(attribute, &value, datatype::inferDatatype<T>());
  }

  private:
  void writeRowsRaw(const std::string& dataset,
                    const void* values,
                    std::size_t rows,
                    std::size_t rowSize,
                    const std::shared_ptr<datatype::Datatype>& type,
                    const std::shared_ptr<datatype::Datatype>& storedType);
  void writeAttributeRaw(const std::string& attribute,
                         const void* value,
                         const std::shared_ptr<datatype::Datatype>& type);
  /// ends the program with a message if a call of HDF5 for `what` gave `status` < 0
  template <typename T>
  T checked(T status, const std::string& what) const;

  std::string name_;
  std::string content_;
  MPI_Comm comm_;
  hid_t file_{};
};

} // namespace seissol::io::writer::file

#endif // SEISSOL_SRC_CORE_IO_WRITER_FILE_SHAREDHDF5FILE_H_
