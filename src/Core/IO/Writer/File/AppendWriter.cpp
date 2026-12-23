// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "AppendWriter.h"

#include "Core/IO/Writer/Instructions/FileAppend.h"

#include <async/ExecInfo.h>
#include <cerrno>
#include <cstddef>
#include <fstream>
#include <ios>
#include <string>
#include <string_view>
#include <system_error>
#include <utils/logger.h>

namespace seissol::io::writer::file {

namespace {
// what errno says about a failure, if anything (the file streams leave it as the system calls
// under them set it); unlike std::strerror, safe on the threads of the output
std::string reason() {
  const int error = errno;
  return error != 0 ? ": " + std::generic_category().message(error) : std::string();
}
} // namespace

void appendToFile(const std::string& path, std::string_view data) {
  // with a stream, as the text files of the receivers were always written: in text mode (i.e.
  // with the line ends of the system), and created if missing
  errno = 0;
  std::ofstream file(path, std::ios::app);
  if (!file) {
    logError() << "Could not open the file" << path << "to append to it" + reason();
  }
  errno = 0;
  file.write(data.data(), static_cast<std::streamsize>(data.size()));
  // a network file system may report a failed write only when the file is closed
  file.close();
  if (!file) {
    logError() << "Could not append" << data.size() << "bytes to the file" << path + reason();
  }
}

void AppendWriter::write(const async::ExecInfo& info, const instructions::FileAppendWrite& write) {
  const auto* data = static_cast<const char*>(write.dataSource->getPointer(info));
  const auto entrySize = write.dataSource->datatype()->size();
  // the records of every rank whose output the executor holds, one after another
  std::size_t offset = 0;
  for (const auto part : write.dataSource->parts(info)) {
    const auto bytes = part * entrySize;
    FileRecords::forEach(data + offset, bytes, [](std::string_view file, std::string_view content) {
      appendToFile(std::string(file), content);
    });
    offset += bytes;
  }
}

} // namespace seissol::io::writer::file
