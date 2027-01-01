// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_WRITER_INSTRUCTIONS_FILEAPPEND_H_
#define SEISSOL_SRC_CORE_IO_WRITER_INSTRUCTIONS_FILEAPPEND_H_

#include "Data.h"
#include "Instruction.h"

#include <cstddef>
#include <functional>
#include <memory>
#include <string_view>
#include <vector>
#include <yaml-cpp/yaml.h>

namespace seissol::io::writer {

/**
 * @brief What a rank appends to files of its own: for every file, the bytes that go behind what it
 * holds, in the order they were added.
 *
 * The records travel to the executor in one buffer, rather than the files being named in the write
 * plan: the plan stays the same on all ranks, as ASYNC mode NODE needs it, while every rank appends
 * to files of its own.
 */
class FileRecords {
  public:
  FileRecords();

  //! @brief Adds @p data , to go behind what @p file holds.
  void add(std::string_view file, std::string_view data);

  //! @brief Removes all records, keeping the memory.
  void clear();

  //! @brief The records, encoded; never null, also without any records.
  [[nodiscard]] const char* data() const;

  //! @brief The size of the encoded records, in bytes.
  [[nodiscard]] std::size_t size() const;

  /**
   * @brief Calls @p visit with the file and the data of every record encoded in the @p size bytes
   * at @p data , in the order they were added.
   */
  static void forEach(const char* data,
                      std::size_t size,
                      const std::function<void(std::string_view, std::string_view)>& visit);

  private:
  std::vector<char> bytes_;
};

namespace instructions {

/**
 * @brief Appends the records of every rank (see FileRecords) to their files.
 *
 * A file takes records from one rank only, and the executor that holds them writes them alone:
 * nothing about it is collective. Every write opens the files, appends to them and closes them
 * again, so that they are complete from one write to the next.
 */
struct FileAppendWrite : public WriteInstruction {
  ~FileAppendWrite() override = default;
  std::shared_ptr<writer::DataSource> dataSource;

  YAML::Node serialize() override;

  explicit FileAppendWrite(std::shared_ptr<writer::DataSource> dataSource);

  explicit FileAppendWrite(YAML::Node node);

  std::vector<std::shared_ptr<DataSource>> dataSources() override;

  //! @brief The write of @p records , which have to stay as they are until it is done.
  static std::shared_ptr<FileAppendWrite> create(const FileRecords& records);
};

} // namespace instructions

} // namespace seissol::io::writer

#endif // SEISSOL_SRC_CORE_IO_WRITER_INSTRUCTIONS_FILEAPPEND_H_
