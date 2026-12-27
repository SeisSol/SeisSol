// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_WRITER_INSTRUCTIONS_BINARY_H_
#define SEISSOL_SRC_CORE_IO_WRITER_INSTRUCTIONS_BINARY_H_

#include "Data.h"
#include "Instruction.h"

#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <yaml-cpp/yaml.h>

namespace seissol::io::writer::instructions {

/// Writes the bytes of a data source to a file, such as the data of an Xdmf output, or the text of
/// an XML or CSV file. Data that is not distributed goes in once, from rank 0.
struct BinaryWrite : public WriteInstruction {
  ~BinaryWrite() override = default;
  std::string filename;
  std::shared_ptr<writer::DataSource> dataSource;
  std::size_t alignment;
  /// Whether the file keeps what it holds if this write opens it; otherwise, it starts anew.
  bool append;
  //! Where in the file data that is not distributed goes; the file stays as it is around it.
  //! Without it, the data goes behind what the file holds.
  std::optional<std::size_t> offset;
  /**
   * Whether every rank writes as many bytes with this write in every plan as in the first one --
   * as the data of a mesh output does, which holds the same cells in every step. Then the ranks
   * need to agree on where their data goes only once, and they write it later on without any
   * collective operation for that. For distributed data only.
   */
  bool fixedLayout{false};
  //! What the data is called, if the file holds nothing else: for the list of the files of the run
  //! (see io::WrittenFiles). The executor does not need it, so it is not in the serialized plan.
  std::string dataset;

  YAML::Node serialize() override;

  BinaryWrite(std::string filename,
              std::shared_ptr<writer::DataSource> dataSource,
              std::size_t alignment,
              bool append,
              std::optional<std::size_t> offset = std::nullopt,
              bool fixedLayout = false);

  explicit BinaryWrite(YAML::Node node);

  std::vector<std::shared_ptr<DataSource>> dataSources() override;
};

} // namespace seissol::io::writer::instructions

#endif // SEISSOL_SRC_CORE_IO_WRITER_INSTRUCTIONS_BINARY_H_
