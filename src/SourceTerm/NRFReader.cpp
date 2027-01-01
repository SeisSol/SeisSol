// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#include "NRFReader.h"

#include "IO/Datatype/Datatype.h"
#include "IO/Datatype/Inference.h"
#include "IO/Reader/File/Hdf5Reader.h"
#include "SourceTerm/NRF.h"

#include <Eigen/Core>
#include <algorithm>
#include <cstddef>
#include <memory>
#include <string>
#include <utils/logger.h>
#include <vector>

namespace {

// NRF files are NetCDF-4 files, and with that, HDF5 files: rconv stores the sources in compound
// types, which only the NetCDF-4 data model has. The records below mirror these types; HDF5
// matches their members by name, so the order of the members in a file does not matter.

struct Vector3Record {
  double x;
  double y;
  double z;
};

struct SubfaultRecord {
  double tinit;
  double timestep;
  double mu;
  double area;
  Vector3Record tan1;
  Vector3Record tan2;
  Vector3Record normal;
};

using seissol::io::datatype::Datatype;
using seissol::io::datatype::StructDatatype;

StructDatatype::MemberInfo
    member(const char* name, std::size_t offset, const std::shared_ptr<Datatype>& datatype) {
  return {.name = name, .offset = offset, .datatype = datatype};
}

std::shared_ptr<Datatype> vector3Datatype() {
  const auto f64 = seissol::io::datatype::inferDatatype<double>();
  return std::make_shared<StructDatatype>(
      std::vector<StructDatatype::MemberInfo>{member("x", offsetof(Vector3Record, x), f64),
                                              member("y", offsetof(Vector3Record, y), f64),
                                              member("z", offsetof(Vector3Record, z), f64)},
      sizeof(Vector3Record));
}

std::shared_ptr<Datatype> subfaultDatatype() {
  const auto f64 = seissol::io::datatype::inferDatatype<double>();
  const auto vector3 = vector3Datatype();
  return std::make_shared<StructDatatype>(
      std::vector<StructDatatype::MemberInfo>{
          member("tinit", offsetof(SubfaultRecord, tinit), f64),
          member("timestep", offsetof(SubfaultRecord, timestep), f64),
          member("mu", offsetof(SubfaultRecord, mu), f64),
          member("area", offsetof(SubfaultRecord, area), f64),
          member("tan1", offsetof(SubfaultRecord, tan1), vector3),
          member("tan2", offsetof(SubfaultRecord, tan2), vector3),
          member("normal", offsetof(SubfaultRecord, normal), vector3)},
      sizeof(SubfaultRecord));
}

Eigen::Vector3d toVector(const Vector3Record& record) {
  return Eigen::Vector3d(record.x, record.y, record.z);
}

seissol::sourceterm::Subfault toSubfault(const SubfaultRecord& record) {
  return {.tinit = record.tinit,
          .timestep = record.timestep,
          .mu = record.mu,
          .area = record.area,
          .tan1 = toVector(record.tan1),
          .tan2 = toVector(record.tan2),
          .normal = toVector(record.normal)};
}

template <typename T>
std::vector<T> readDataset(seissol::io::reader::file::Hdf5Reader& reader,
                           const std::string& name,
                           const std::shared_ptr<Datatype>& type) {
  // the sample lists of unused slip directions are empty
  if (reader.dataCount(name) == 0) {
    return {};
  }
  return reader.readData<T>(name, type);
}

} // namespace

namespace seissol::sourceterm {

void checkNRF(const NRF& nrf, const std::string& filename) {
  const auto sourceCount = nrf.centres.size();
  if (nrf.subfaults.size() != sourceCount) {
    logError() << "The NRF file" << filename << "holds" << sourceCount << "centres, but"
               << nrf.subfaults.size() << "subfaults.";
  }
  if (nrf.sroffsets.size() != sourceCount + 1) {
    logError() << "The NRF file" << filename << "needs" << sourceCount + 1
               << "rows of slip rate offsets for its" << sourceCount << "sources, but holds"
               << nrf.sroffsets.size() << ".";
  }

  // the offsets slice the slip rate samples per source; out of range, they would read past them
  for (std::size_t j = 0; j < nrf.sliprates.size(); ++j) {
    for (std::size_t i = 0; i < sourceCount; ++i) {
      if (nrf.sroffsets[i + 1][j] < nrf.sroffsets[i][j]) {
        logError() << "The slip rate offsets of the NRF file" << filename << "decrease from row"
                   << i << "to row" << i + 1 << "in direction" << j + 1 << ".";
      }
    }
    if (nrf.sroffsets[sourceCount][j] > nrf.sliprates[j].size()) {
      logError() << "The NRF file" << filename << "holds" << nrf.sliprates[j].size()
                 << "slip rate samples in direction" << j + 1 << "but offsets up to"
                 << nrf.sroffsets[sourceCount][j] << ".";
    }
  }
}

void readNRF(const char* filename, NRF& nrf) {
  // every rank reads the whole file, since it picks the sources of its own mesh part afterwards;
  // and the check of a parameter file (seissol --check) reads it without MPI
  io::reader::file::Hdf5Reader reader;
  reader.openFile(filename);

  const auto centres = readDataset<Vector3Record>(reader, "centres", vector3Datatype());
  const auto subfaults = readDataset<SubfaultRecord>(reader, "subfaults", subfaultDatatype());
  const auto offsetColumns = reader.dataRowSize("sroffsets");
  const auto offsets =
      readDataset<unsigned>(reader, "sroffsets", io::datatype::inferDatatype<unsigned>());
  for (std::size_t i = 0; i < nrf.sliprates.size(); ++i) {
    nrf.sliprates[i] = readDataset<double>(
        reader, "sliprates" + std::to_string(i + 1), io::datatype::inferDatatype<double>());
  }

  reader.closeFile();

  if (offsetColumns != nrf.sliprates.size()) {
    logError() << "The NRF file" << filename << "holds slip rate offsets for" << offsetColumns
               << "directions instead of" << nrf.sliprates.size() << ".";
  }

  nrf.centres.resize(centres.size());
  std::ranges::transform(centres, nrf.centres.begin(), toVector);

  nrf.subfaults.resize(subfaults.size());
  std::ranges::transform(subfaults, nrf.subfaults.begin(), toSubfault);

  nrf.sroffsets.resize(offsets.size() / offsetColumns);
  for (std::size_t i = 0; i < offsets.size(); ++i) {
    nrf.sroffsets[i / offsetColumns][i % offsetColumns] = offsets[i];
  }

  checkNRF(nrf, filename);
}

} // namespace seissol::sourceterm
