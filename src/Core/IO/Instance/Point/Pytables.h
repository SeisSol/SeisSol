// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_INSTANCE_POINT_PYTABLES_H_
#define SEISSOL_SRC_CORE_IO_INSTANCE_POINT_PYTABLES_H_

#include "Core/IO/Datatype/Datatype.h"
#include "Core/IO/Instance/Point/TableWriter.h"
#include "Core/IO/Writer/Instructions/Data.h"
#include "Core/IO/Writer/Instructions/Hdf5.h"

#include <memory>
#include <string>
namespace seissol::io::instance::point {

/// A table in an HDF5 file in the format of PyTables
/// (https://www.pytables.org/usersguide/file_format.html), with the rows of all ranks. Its dataset
/// does not grow, so a run can write it once only.
class Pytables : public TableWriter {
  public:
  ~Pytables() override = default;
  explicit Pytables(std::string name);

  std::function<writer::Writer(const std::string&, std::size_t, double)> makeWriter() override;

  private:
  std::vector<char> rowstorageCopy_;
};

} // namespace seissol::io::instance::point

#endif // SEISSOL_SRC_CORE_IO_INSTANCE_POINT_PYTABLES_H_
