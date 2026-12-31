// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_READER_DATAFIELD_NETCDFCLASSIC_H_
#define SEISSOL_SRC_READER_DATAFIELD_NETCDFCLASSIC_H_

// The classic format of NetCDF, by its specification ("The NetCDF Classic Format Specification" in
// the documentation of netCDF): a file starts with the magic CDF and its version -- 1, 2 with
// offsets of 64 bits, or 5 with sizes of 64 bits as well -- and a header of the dimensions, the
// attributes and the variables, and then has the values of each variable, big endian, in the order
// of its dimensions. A variable whose first dimension is the unlimited one has a part of its values
// in every record. SeisSol reads it by itself, since HDF5 does not, and netCDF is optional.

#include "Reader/Datafield/GridFile.h"

#include <memory>
#include <string>
#include <string_view>

namespace seissol::reader::datafield {

/// Whether a file whose first bytes are `start` is one in the classic format of NetCDF.
[[nodiscard]] bool isClassicNetcdf(std::string_view start);

/// The variable `name` of the file `path`, in the classic format. A one-dimensional variable that
/// has the name of its dimension gives the coordinates of the nodes along it. Throws
/// std::runtime_error, with what is wrong, where the file has no such variable, or its header or
/// the values of the variable are not all there.
[[nodiscard]] std::unique_ptr<GridVariable> openClassicNetcdf(const std::string& path,
                                                              const std::string& name);

} // namespace seissol::reader::datafield

#endif // SEISSOL_SRC_READER_DATAFIELD_NETCDFCLASSIC_H_
