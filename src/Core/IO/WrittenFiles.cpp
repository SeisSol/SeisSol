// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "WrittenFiles.h"

#include "Core/Common/Filesystem.h"
#include "Core/Common/Json.h"

#include <filesystem>
#include <mutex>
#include <string>
#include <system_error>
#include <vector>

namespace seissol::io {

namespace {

//! @brief The format of the file @p path , which its extension tells.
std::string formatOf(const std::filesystem::path& path) {
  const auto extension = path.extension().string();
  if (extension == ".bin") {
    return "binary";
  }
  if (extension == ".dat") {
    return "text";
  }
  if (extension == ".h5") {
    return "hdf5";
  }
  return extension.empty() ? extension : extension.substr(1);
}

} // namespace

void WrittenFiles::setBackupStamp(const std::string& stamp) {
  const std::scoped_lock lock(mutex_);
  backupStamp_ = stamp;
}

void WrittenFiles::add(const std::string& path,
                       const std::string& output,
                       EarlierFile earlier,
                       const std::vector<std::string>& datasets) {
  const std::scoped_lock lock(mutex_);
  if (!paths_.insert(path).second) {
    return;
  }
  std::error_code error;
  const bool exists = earlier != EarlierFile::Replaced && std::filesystem::exists(path, error);
  if (exists && earlier == EarlierFile::BackedUp) {
    files_.push_back(File{.path = backupPath(path, backupStamp_).string(),
                          .output = output,
                          .datasets = datasets,
                          .backup = true});
  }
  files_.push_back(File{.path = path,
                        .output = output,
                        .datasets = datasets,
                        .continued = exists && earlier == EarlierFile::Continued});
}

json::Value WrittenFiles::describe(const std::filesystem::path& directory) const {
  const std::scoped_lock lock(mutex_);
  const auto base = directory.lexically_normal();
  auto files = json::Value::array();
  for (const auto& file : files_) {
    const auto path = std::filesystem::path(file.path).lexically_normal();
    // (there is none between a path from the root and one from the working directory)
    const auto relative = path.lexically_relative(base);
    json::Value entry;
    entry["path"] = (relative.empty() ? path : relative).generic_string();
    entry["output"] = file.output;
    entry["format"] = formatOf(path);
    if (!file.datasets.empty()) {
      entry["datasets"] = json::Value::arrayOf(file.datasets);
    }
    if (file.continued) {
      entry["continued"] = true;
    }
    if (file.backup) {
      entry["backup"] = true;
    }
    files.push(entry);
  }
  return files;
}

} // namespace seissol::io
