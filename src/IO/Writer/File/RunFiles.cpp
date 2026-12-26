// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "RunFiles.h"

#include "Common/Filesystem.h"

#include <cstddef>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <ios>
#include <map>
#include <sstream>
#include <string>
#include <system_error>
#include <utils/logger.h>
#include <utils/timeutils.h>

namespace seissol::io::writer::file {

namespace {

/// The name that a file gets when it is moved out of the way.
std::filesystem::path backupPath(const std::filesystem::path& path) {
  // one stamp for all files of this process, so that the backups of one restart belong together
  static const std::string Stamp =
      utils::TimeUtils::timeAsString(BackupTimeStampFormat, std::time(nullptr));
  auto backup = path;
  backup.replace_filename(path.stem().string() + ".bak_" + Stamp + path.extension().string());
  return backup;
}

/// Lets the Xdmf file `path`, a backup, refer to the backups of its data. It names the files with
/// the data relative to its own directory: `>name.bin<`, or `>name.h5:/dataset<`. Those which have
/// not been moved keep their names. If it does not succeed, it returns false, and the file is as it
/// was.
bool referToBackups(const std::filesystem::path& path) {
  std::ifstream source(path, std::ios::binary);
  std::ostringstream buffer;
  buffer << source.rdbuf();
  if (!source || !buffer) {
    return false;
  }
  // (Windows does not replace a file that is open)
  source.close();
  const auto content = buffer.str();

  std::map<std::string, std::string> names;
  const auto nameNow = [&](const std::string& name) {
    const auto [entry, unknown] = names.try_emplace(name, name);
    if (unknown) {
      const auto backup = backupPath(path.parent_path() / name);
      if (seissol::directoryExists(std::filesystem::directory_entry(backup))) {
        entry->second = backup.filename().string();
      }
    }
    return entry->second;
  };

  std::string updated;
  std::size_t done = 0;
  for (auto begin = content.find('>'); begin != std::string::npos;
       begin = content.find('>', begin + 1)) {
    const auto end = content.find('<', begin);
    if (end == std::string::npos) {
      break;
    }
    const auto text = content.substr(begin + 1, end - begin - 1);
    const auto dataset = text.find(".h5:/");
    if (dataset == std::string::npos && !text.ends_with(".bin")) {
      continue;
    }
    const auto name = dataset == std::string::npos ? text : text.substr(0, dataset + 3);
    updated.append(content, done, begin + 1 - done);
    updated.append(nameNow(name));
    done = begin + 1 + name.size();
  }
  updated.append(content, done);

  // the file is never incomplete under its name: without it, nobody can tell what the data are
  auto draft = path;
  draft += ".new";
  std::ofstream target(draft, std::ios::binary);
  target << updated;
  target.close();
  std::error_code error;
  if (target) {
    std::filesystem::rename(draft, path, error);
  }
  if (!target || error) {
    std::filesystem::remove(draft, error);
    return false;
  }
  return true;
}

} // namespace

void backUpFile(const std::string& name) {
  const auto path = std::filesystem::path(name);
  if (!seissol::directoryExists(std::filesystem::directory_entry(path))) {
    return;
  }
  const auto backup = backupPath(path);
  std::filesystem::rename(path, backup);
  if (path.extension() == ".xdmf" && !referToBackups(backup)) {
    logWarning() << "The backup" << backup.string()
                 << "still names the data files of the new run. Those of its own run have the same "
                    "time stamp in their names as the backup.";
  }
}

} // namespace seissol::io::writer::file
