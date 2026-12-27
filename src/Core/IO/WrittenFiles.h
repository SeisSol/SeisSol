// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_WRITTENFILES_H_
#define SEISSOL_SRC_CORE_IO_WRITTENFILES_H_

#include "Core/Common/Json.h"

#include <cstdint>
#include <filesystem>
#include <mutex>
#include <string>
#include <unordered_set>
#include <vector>

namespace seissol::io {

//! @brief What becomes of a file that an earlier run left where this one writes.
enum class EarlierFile : std::uint8_t {
  //! This run writes it anew.
  Replaced,
  //! This run writes it anew, and keeps the earlier one under its backup name (see backupPath()).
  BackedUp,
  //! This run appends to it.
  Continued
};

/**
 * @brief The files that a run writes, each with the output that it belongs to.
 *
 * Whatever writes a file adds it here, so that the summary of the run can list them all (see
 * monitoring::RunSummary). Rank 0 writes the summary; the files that the other ranks add do not
 * show up in it, so it adds those which only they write as well. The outputs may add their files
 * from any thread.
 */
class WrittenFiles {
  public:
  /**
   * @brief Sets the time stamp in the names of the backups of the run; before the first one.
   */
  void setBackupStamp(const std::string& stamp);

  /**
   * @brief Adds the file @p path of the output @p output , if it is not here yet.
   *
   * To be called before the run opens the file or moves an earlier one out of the way: with
   * anything but EarlierFile::Replaced for @p earlier , it looks whether there is an earlier one.
   * Then its backup is added as well, or the file is marked as one that was continued.
   *
   * @p datasets names what is in a file that does not tell by itself, i.e. in a raw binary one.
   */
  void add(const std::string& path,
           const std::string& output,
           EarlierFile earlier = EarlierFile::Replaced,
           const std::vector<std::string>& datasets = {});

  /**
   * @brief The files as the summary gives them, in the order they were added, with their paths
   * relative to @p directory .
   */
  [[nodiscard]] json::Value describe(const std::filesystem::path& directory) const;

  private:
  /// What the summary says about a file: its path, the output it belongs to and, for a raw binary
  /// one, what is in it; whether the run appends to an earlier file, or whether it is the backup of
  /// one.
  struct File {
    std::string path;
    std::string output;
    std::vector<std::string> datasets;
    bool continued{false};
    bool backup{false};
  };

  mutable std::mutex mutex_;
  std::string backupStamp_;
  std::vector<File> files_;
  std::unordered_set<std::string> paths_;
};

} // namespace seissol::io

#endif // SEISSOL_SRC_CORE_IO_WRITTENFILES_H_
