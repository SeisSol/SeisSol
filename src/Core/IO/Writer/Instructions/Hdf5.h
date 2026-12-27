// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_WRITER_INSTRUCTIONS_HDF5_H_
#define SEISSOL_SRC_CORE_IO_WRITER_INSTRUCTIONS_HDF5_H_

#include "Data.h"
#include "Instruction.h"

#include <memory>
#include <optional>
#include <string>
#include <yaml-cpp/yaml.h>

namespace seissol::io::writer::instructions {

/// A place in an HDF5 file: the groups from the outermost on, and possibly a dataset in the last of
/// them.
class Hdf5Location {
  public:
  /// From `file:group/group`, with no slash behind the colon; all names count as groups.
  explicit Hdf5Location(const std::string& longstring);

  Hdf5Location(std::string file,
               const std::vector<std::string>& groups,
               const std::optional<std::string>& dataset = std::optional<std::string>());

  explicit Hdf5Location(YAML::Node node);

  [[nodiscard]] std::string file() const;
  [[nodiscard]] std::vector<std::string> groups() const;
  [[nodiscard]] std::optional<std::string> dataset() const;
  [[nodiscard]] std::string infilePath() const;

  [[nodiscard]] std::optional<Hdf5Location> commonLocation(const Hdf5Location& other) const;

  YAML::Node serialize();

  private:
  std::string fileP_;
  std::vector<std::string> groupsP_;
  std::optional<std::string> datasetP_;
};

/// Writes an attribute of a group or a dataset, in place of one with the same name. Its data cannot
/// be distributed.
struct Hdf5AttributeWrite : public WriteInstruction {
  ~Hdf5AttributeWrite() override = default;
  Hdf5Location location;
  std::string name;
  std::shared_ptr<writer::DataSource> dataSource;

  YAML::Node serialize() override;

  Hdf5AttributeWrite(Hdf5Location location,
                     std::string name,
                     std::shared_ptr<writer::DataSource> dataSource);

  explicit Hdf5AttributeWrite(YAML::Node node);

  std::vector<std::shared_ptr<DataSource>> dataSources() override;
};

/// Creates or extends a dataset of the type `targetType`, to which HDF5 converts the data.
/// `compress` is the level of the deflate compression, zero for none.
struct Hdf5DataWrite : public WriteInstruction {
  ~Hdf5DataWrite() override = default;
  Hdf5Location location;
  std::string name;
  std::shared_ptr<writer::DataSource> dataSource;
  std::shared_ptr<datatype::Datatype> targetType;
  int compress;

  /**
   * @brief Writes @p dataSource to a dataset.
   *
   * Whether the dataset is written once or extended by every write follows from the shape of the
   * source: a dimension marked as appended makes the dataset unlimited there, and every write
   * lands behind what is already in it.
   */
  Hdf5DataWrite(Hdf5Location location,
                std::string name,
                std::shared_ptr<writer::DataSource> dataSource,
                std::shared_ptr<datatype::Datatype> targetType,
                int compress = 0);

  YAML::Node serialize() override;

  explicit Hdf5DataWrite(YAML::Node node);

  std::vector<std::shared_ptr<DataSource>> dataSources() override;
};

/// Writes a link to a group or dataset of another file (`remote`), whose name is stored as given.
struct Hdf5LinkExternalWrite : public WriteInstruction {
  ~Hdf5LinkExternalWrite() override = default;
  Hdf5Location location;
  std::string name;
  Hdf5Location remote;

  YAML::Node serialize() override;

  Hdf5LinkExternalWrite(Hdf5Location location, std::string name, Hdf5Location remote);

  explicit Hdf5LinkExternalWrite(YAML::Node node);

  std::vector<std::shared_ptr<DataSource>> dataSources() override;
};
} // namespace seissol::io::writer::instructions

#endif // SEISSOL_SRC_CORE_IO_WRITER_INSTRUCTIONS_HDF5_H_
