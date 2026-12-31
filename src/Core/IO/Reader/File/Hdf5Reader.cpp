// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Hdf5Reader.h"

#include "Core/Common/Literals.h"
#include "Core/IO/Datatype/Datatype.h"
#include "Core/IO/Datatype/HDF5Type.h"
#include "Core/Parallel/MPI.h"

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <hdf5.h>
#include <memory>
#include <mpi.h>
#include <stack>
#include <string>
#include <utils/logger.h>
#include <vector>

namespace {
#define _eh(x) _ehh(x, __FILE__, __LINE__)

hid_t _ehh(hid_t data, const char* file, int line) {
  if (data < 0) {
    H5Eprint(H5Eget_current_stack(), stdout);
    logError() << "HDF5 error:" << data << "at" << file << ":" << line;
  }
  return data;
}
} // namespace

namespace seissol::io::reader::file {

Hdf5Reader::Hdf5Reader(MPI_Comm comm) : comm_(comm) {}
Hdf5Reader::Hdf5Reader() : comm_(MPI_COMM_NULL) {}
void Hdf5Reader::checkExistence(const std::string& name, const std::string& type) {
  if (handles_.empty()) {
    // we're opening a file, i.e. we'd need to check for the existence here
  } else if (type == "attribute") {
    // TODO: change type to enum
    if (_eh(H5Aexists(handles_.top(), name.c_str())) == 0) {
      logError() << "The " << type.c_str() << name << "does not exist in the given Hdf5 file.";
    }
  } else {
    // groups + datasets
    if (_eh(H5Lexists(handles_.top(), name.c_str(), H5P_DEFAULT)) == 0) {
      logError() << "The " << type.c_str() << name << "does not exist in the given Hdf5 file.";
    }
  }
}

void Hdf5Reader::openFile(const std::string& name) {
  checkExistence(name, "file");
  const hid_t h5falist = _eh(H5Pcreate(H5P_FILE_ACCESS));
#ifdef H5F_LIBVER_V18
  _eh(H5Pset_libver_bounds(h5falist, H5F_LIBVER_V18, H5F_LIBVER_V18));
#else
  _eh(H5Pset_libver_bounds(h5falist, H5F_LIBVER_LATEST, H5F_LIBVER_LATEST));
#endif
  if (comm_ != MPI_COMM_NULL) {
    _eh(H5Pset_fapl_mpio(h5falist, comm_, MPI_INFO_NULL));
  }
  const hid_t file = _eh(H5Fopen(name.c_str(), H5F_ACC_RDONLY, h5falist));
  _eh(H5Pclose(h5falist));

  handles_.push(file);
}
void Hdf5Reader::openGroup(const std::string& name) {
  checkExistence(name, "group");
  const hid_t handle = _eh(H5Gopen(handles_.top(), name.c_str(), H5P_DEFAULT));
  handles_.push(handle);
}
bool Hdf5Reader::hasAttribute(const std::string& name) {
  return _eh(H5Aexists(handles_.top(), name.c_str())) > 0;
}
std::size_t Hdf5Reader::attributeCount(const std::string& name) {
  checkExistence(name, "attribute");
  const hid_t attr = _eh(H5Aopen(handles_.top(), name.c_str(), H5P_DEFAULT));
  const hid_t attrspace = _eh(H5Aget_space(attr));
  const hid_t rank = _eh(H5Sget_simple_extent_ndims(attrspace));
  std::vector<hsize_t> dims(rank);
  _eh(H5Sget_simple_extent_dims(attrspace, dims.data(), nullptr));
  _eh(H5Sclose(attrspace));
  _eh(H5Aclose(attr));
  return dims[0];
}
void Hdf5Reader::readAttributeRaw(void* data,
                                  const std::string& name,
                                  const std::shared_ptr<datatype::Datatype>& type) {
  checkExistence(name, "attribute");
  const hid_t attr = _eh(H5Aopen(handles_.top(), name.c_str(), H5P_DEFAULT));
  _eh(H5Aread(attr, datatype::convertToHdf5(type), data));
  _eh(H5Aclose(attr));
}
std::string Hdf5Reader::readAttributeString(const std::string& name) {
  checkExistence(name, "attribute");
  const hid_t attr = _eh(H5Aopen(handles_.top(), name.c_str(), H5P_DEFAULT));
  const hid_t type = _eh(H5Aget_type(attr));
  if (H5Tget_class(type) != H5T_STRING || _eh(H5Tis_variable_str(type)) > 0) {
    logError() << "The attribute" << name << "is no string of a fixed length.";
  }
  std::string value(H5Tget_size(type), '\0');
  _eh(H5Aread(attr, type, value.data()));
  _eh(H5Tclose(type));
  _eh(H5Aclose(attr));
  return value;
}
bool Hdf5Reader::hasEntry(const std::string& name) {
  return _eh(H5Lexists(handles_.top(), name.c_str(), H5P_DEFAULT)) > 0;
}
std::size_t Hdf5Reader::dataCount(const std::string& name) {
  checkExistence(name, "dataset");
  const hid_t dataset = _eh(H5Dopen(handles_.top(), name.c_str(), H5P_DEFAULT));
  const hid_t dataspace = _eh(H5Dget_space(dataset));
  const hid_t rank = _eh(H5Sget_simple_extent_ndims(dataspace));
  std::vector<hsize_t> dims(rank);
  _eh(H5Sget_simple_extent_dims(dataspace, dims.data(), nullptr));
  _eh(H5Sclose(dataspace));
  _eh(H5Dclose(dataset));

  if (comm_ == MPI_COMM_NULL) {
    return dims[0];
  }
  const int mpisize = seissol::Mpi::sizeOf(comm_);
  const int mpirank = seissol::Mpi::rankOf(comm_);

  return dims[0] / mpisize + ((dims[0] % mpisize) > static_cast<std::size_t>(mpirank) ? 1 : 0);
}
std::size_t Hdf5Reader::dataRowSize(const std::string& name) {
  checkExistence(name, "dataset");
  const hid_t dataset = _eh(H5Dopen(handles_.top(), name.c_str(), H5P_DEFAULT));
  const hid_t dataspace = _eh(H5Dget_space(dataset));
  const hid_t rank = _eh(H5Sget_simple_extent_ndims(dataspace));
  std::vector<hsize_t> dims(rank);
  _eh(H5Sget_simple_extent_dims(dataspace, dims.data(), nullptr));
  _eh(H5Sclose(dataspace));
  _eh(H5Dclose(dataset));

  std::size_t rowSize = 1;
  for (std::size_t i = 1; i < dims.size(); ++i) {
    rowSize *= dims[i];
  }
  return rowSize;
}
std::vector<std::size_t> Hdf5Reader::dataValueShape(const std::string& name) {
  checkExistence(name, "dataset");
  const hid_t dataset = _eh(H5Dopen(handles_.top(), name.c_str(), H5P_DEFAULT));
  const hid_t type = _eh(H5Dget_type(dataset));
  std::vector<std::size_t> shape;
  if (H5Tget_class(type) == H5T_ARRAY) {
    std::vector<hsize_t> dims(static_cast<std::size_t>(_eh(H5Tget_array_ndims(type))));
    _eh(H5Tget_array_dims2(type, dims.data()));
    shape.assign(dims.begin(), dims.end());
  }
  _eh(H5Tclose(type));
  _eh(H5Dclose(dataset));
  return shape;
}

void Hdf5Reader::readDataRaw(void* data,
                             const std::string& name,
                             std::size_t count,
                             const std::shared_ptr<datatype::Datatype>& targetType) {
  checkExistence(name, "dataset");
  const hid_t h5alist = H5Pcreate(H5P_DATASET_XFER);
  _eh(h5alist);
  _eh(H5Pset_dxpl_mpio(h5alist, H5FD_MPIO_COLLECTIVE));

  const hid_t dataset = _eh(H5Dopen(handles_.top(), name.c_str(), H5P_DEFAULT));
  const hid_t dataspace = _eh(H5Dget_space(dataset));

  const hid_t datatype = datatype::convertToHdf5(targetType);

  const hid_t rank = _eh(H5Sget_simple_extent_ndims(dataspace));
  std::vector<hsize_t> dims(rank);
  _eh(H5Sget_simple_extent_dims(dataspace, dims.data(), nullptr));

  std::size_t dimprod = 1;
  for (std::size_t i = 1; i < dims.size(); ++i) {
    dimprod *= dims[i];
  }

  const std::size_t chunksize = std::max(1_UZ, 2'000'000'000_UZ / (targetType->size() * dimprod));
  const std::size_t rounds =
      seissol::Mpi::mpi.allreduce((count + chunksize - 1) / chunksize, MPI_MAX, comm_);
  const std::size_t start = seissol::Mpi::mpi.scan(count, MPI_SUM, false, comm_);

  std::vector<hsize_t> nullstart(rank);
  std::vector<hsize_t> readcount(rank);
  std::vector<hsize_t> filepos(rank);

  std::size_t subsize = 1;
  for (std::size_t i = 1; i < readcount.size(); ++i) {
    readcount[i] = dims[i];
    subsize *= dims[i];
  }
  readcount[0] = std::min(chunksize, count);

  filepos[0] = start;

  const hid_t memspace = _eh(H5Screate_simple(rank, readcount.data(), nullptr));

  std::size_t read = 0;

  auto* ptr = reinterpret_cast<unsigned char*>(data);

  for (std::size_t i = 0; i < rounds; ++i) {
    filepos[0] = start + read;
    readcount[0] = std::min(chunksize, count - read);

    _eh(H5Sselect_hyperslab(
        memspace, H5S_SELECT_SET, nullstart.data(), nullptr, readcount.data(), nullptr));
    _eh(H5Sselect_hyperslab(
        dataspace, H5S_SELECT_SET, filepos.data(), nullptr, readcount.data(), nullptr));
    _eh(H5Dread(dataset, datatype, memspace, dataspace, h5alist, ptr));

    read += readcount[0];
    ptr += readcount[0] * subsize * targetType->size();
  }

  _eh(H5Pclose(h5alist));
  _eh(H5Sclose(memspace));
  _eh(H5Sclose(dataspace));
  _eh(H5Dclose(dataset));
}
void Hdf5Reader::readRowsRaw(void* data,
                             const std::string& name,
                             const std::vector<std::size_t>& rows,
                             const std::shared_ptr<datatype::Datatype>& targetType) {
  checkExistence(name, "dataset");
  const hid_t dataset = _eh(H5Dopen(handles_.top(), name.c_str(), H5P_DEFAULT));
  const hid_t dataspace = _eh(H5Dget_space(dataset));
  const hid_t datatype = datatype::convertToHdf5(targetType);
  const hid_t rank = _eh(H5Sget_simple_extent_ndims(dataspace));
  std::vector<hsize_t> count(rank);
  _eh(H5Sget_simple_extent_dims(dataspace, count.data(), nullptr));
  const auto total = count[0];
  std::size_t rowSize = targetType->size();
  for (std::size_t i = 1; i < count.size(); ++i) {
    rowSize *= count[i];
  }
  const std::size_t largestPart = std::max(1_UZ, 2'000'000'000_UZ / rowSize);

  // rows that follow each other are read at once
  std::vector<hsize_t> start(rank);
  auto* target = reinterpret_cast<unsigned char*>(data);
  for (std::size_t first = 0; first < rows.size();) {
    std::size_t next = first + 1;
    while (next < rows.size() && rows[next] == rows[next - 1] + 1 && next - first < largestPart) {
      ++next;
    }
    if (rows[next - 1] >= total) {
      logError() << "The dataset" << name << "has" << total << "rows, but not the row"
                 << rows[next - 1];
    }
    start[0] = rows[first];
    count[0] = next - first;
    const hid_t memspace = _eh(H5Screate_simple(rank, count.data(), nullptr));
    _eh(H5Sselect_hyperslab(
        dataspace, H5S_SELECT_SET, start.data(), nullptr, count.data(), nullptr));
    _eh(H5Dread(dataset, datatype, memspace, dataspace, H5P_DEFAULT, target));
    _eh(H5Sclose(memspace));
    target += (next - first) * rowSize;
    first = next;
  }

  _eh(H5Sclose(dataspace));
  _eh(H5Dclose(dataset));
}
void Hdf5Reader::closeGroup() {
  _eh(H5Gclose(handles_.top()));
  handles_.pop();
}
void Hdf5Reader::closeFile() {
  _eh(H5Fclose(handles_.top()));
  handles_.pop();
}
} // namespace seissol::io::reader::file
