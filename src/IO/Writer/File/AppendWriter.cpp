// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "AppendWriter.h"

#include "IO/Writer/Instructions/FileAppend.h"

#include <async/ExecInfo.h>
#include <cerrno>
#include <cstddef>
#include <fcntl.h>
#include <string>
#include <string_view>
#include <system_error>
#include <unistd.h>
#include <utils/logger.h>

namespace seissol::io::writer::file {

namespace {
// what errno says, as text; unlike std::strerror, safe on the threads of the output
std::string errorText(int error) { return std::generic_category().message(error); }
} // namespace

void appendToFile(const std::string& path, std::string_view data) {
  // as an std::ofstream opened to append would: created if missing, with the permissions the umask
  // leaves
  // NOLINTNEXTLINE(cppcoreguidelines-pro-type-vararg,hicpp-vararg)
  const int file = ::open(path.c_str(), O_WRONLY | O_APPEND | O_CREAT | O_CLOEXEC, 0666);
  if (file < 0) {
    const int error = errno;
    logError() << "Could not open the file" << path << "to append to it:" << errorText(error);
  }
  std::size_t written = 0;
  while (written < data.size()) {
    const auto result = ::write(file, data.data() + written, data.size() - written);
    if (result < 0 && errno == EINTR) {
      continue;
    }
    if (result <= 0) {
      const int error = result < 0 ? errno : 0;
      logError() << "Could not write to the file" << path << ": it took" << written << "of"
                 << data.size() << "bytes"
                 << (error != 0 ? "(" + errorText(error) + ")." : std::string("."));
    }
    written += static_cast<std::size_t>(result);
  }
  // a network file system may report a failed write only here
  if (::close(file) != 0) {
    const int error = errno;
    logError() << "Could not close the file" << path
               << "after appending to it:" << errorText(error);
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
