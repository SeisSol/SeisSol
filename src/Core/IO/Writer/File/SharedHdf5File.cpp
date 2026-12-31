// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "SharedHdf5File.h"

#include "Core/IO/Datatype/Datatype.h"
#include "Core/IO/Datatype/HDF5Type.h"
#include "Core/Parallel/MPI.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <hdf5.h>
#include <memory>
#include <mpi.h>
#include <string>
#include <utility>
#include <utils/logger.h>

namespace seissol::io::writer::file {

template <typename T>
T SharedHdf5File::checked(T status, const std::string& what) const {
  if (status < 0) {
    logError() << "Writing" << content_ << "to" << name_ << "failed in" << what;
  }
  return status;
}

SharedHdf5File::SharedHdf5File(std::string name, std::string content, MPI_Comm comm)
    : name_(std::move(name)), content_(std::move(content)), comm_(comm) {
  const hid_t access = checked(H5Pcreate(H5P_FILE_ACCESS), "H5Pcreate");
  checked(H5Pset_fapl_mpio(access, comm, MPI_INFO_NULL), "H5Pset_fapl_mpio");
  file_ = checked(H5Fcreate(name_.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, access), "H5Fcreate");
  checked(H5Pclose(access), "H5Pclose");
}

SharedHdf5File::~SharedHdf5File() { checked(H5Fclose(file_), "H5Fclose"); }

void SharedHdf5File::writeRowsRaw(const std::string& dataset,
                                  const void* values,
                                  std::size_t rows,
                                  std::size_t rowSize,
                                  const std::shared_ptr<datatype::Datatype>& type,
                                  const std::shared_ptr<datatype::Datatype>& storedType) {
  const auto count = static_cast<std::uint64_t>(rows);
  const auto first = Mpi::mpi.scan(count, MPI_SUM, false, comm_);
  const auto total = Mpi::mpi.allreduce(count, MPI_SUM, comm_);

  // (a single value per row makes the dataset a list)
  const int rank = rowSize == 1 ? 1 : 2;
  const std::array<hsize_t, 2> globalSize{total, rowSize};
  const hid_t fileSpace = checked(H5Screate_simple(rank, globalSize.data(), nullptr), dataset);

  const hid_t memoryType = checked(datatype::convertToHdf5(type), dataset);
  const hid_t fileType = checked(datatype::convertToHdf5(storedType), dataset);
  const hid_t written = checked(
      H5Dcreate(file_, dataset.c_str(), fileType, fileSpace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT),
      dataset);
  const hid_t transfer = checked(H5Pcreate(H5P_DATASET_XFER), dataset);
  checked(H5Pset_dxpl_mpio(transfer, H5FD_MPIO_COLLECTIVE), dataset);

  // in parts, as MPI-IO may take no more than 2^31 bytes at once; a rank without rows left takes
  // part in the others' calls
  const auto largestPart =
      std::max(std::uint64_t{1}, std::uint64_t{2'000'000'000} / (rowSize * type->size()));
  const auto parts = Mpi::mpi.allreduce((count + largestPart - 1) / largestPart, MPI_MAX, comm_);
  const auto* source = static_cast<const unsigned char*>(values);
  for (std::uint64_t part = 0; part < parts; ++part) {
    const auto done = std::min(part * largestPart, count);
    const std::array<hsize_t, 2> start{first + done, 0};
    const std::array<hsize_t, 2> size{std::min(largestPart, count - done), rowSize};
    const hid_t memorySpace = checked(H5Screate_simple(rank, size.data(), nullptr), dataset);
    if (size[0] > 0) {
      checked(H5Sselect_hyperslab(
                  fileSpace, H5S_SELECT_SET, start.data(), nullptr, size.data(), nullptr),
              dataset);
    } else {
      checked(H5Sselect_none(fileSpace), dataset);
      checked(H5Sselect_none(memorySpace), dataset);
    }
    checked(H5Dwrite(written,
                     memoryType,
                     memorySpace,
                     fileSpace,
                     transfer,
                     source + done * rowSize * type->size()),
            dataset);
    checked(H5Sclose(memorySpace), dataset);
  }
  checked(H5Pclose(transfer), dataset);
  checked(H5Dclose(written), dataset);
  checked(H5Sclose(fileSpace), dataset);
}

void SharedHdf5File::writeAttributeRaw(const std::string& attribute,
                                       const void* value,
                                       const std::shared_ptr<datatype::Datatype>& type) {
  const hid_t space = checked(H5Screate(H5S_SCALAR), attribute);
  const hid_t valueType = checked(datatype::convertToHdf5(type), attribute);
  const hid_t written = checked(
      H5Acreate(file_, attribute.c_str(), valueType, space, H5P_DEFAULT, H5P_DEFAULT), attribute);
  checked(H5Awrite(written, valueType, value), attribute);
  checked(H5Aclose(written), attribute);
  checked(H5Sclose(space), attribute);
}

} // namespace seissol::io::writer::file
