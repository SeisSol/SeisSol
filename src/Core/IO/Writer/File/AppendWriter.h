// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_WRITER_FILE_APPENDWRITER_H_
#define SEISSOL_SRC_CORE_IO_WRITER_FILE_APPENDWRITER_H_

#include "Core/IO/Writer/Instructions/FileAppend.h"

#include <string>
#include <string_view>

namespace async {
class ExecInfo;
} // namespace async

namespace seissol::io::writer::file {

/**
 * @brief Appends @p data to the file @p path , which it creates if there is none, and closes it.
 *
 * Writes in text mode, i.e. with the line ends of the system, as an std::ofstream does by default.
 * Ends the program if the file cannot be opened, written to or closed, the last of which is where
 * a network file system may report that a write failed.
 */
void appendToFile(const std::string& path, std::string_view data);

/**
 * @brief Carries out the FileAppendWrite instructions of a write plan.
 *
 * The executor of ASYNC mode NODE holds the records of several ranks, one after another; each
 * file takes records from one of them only, so the writes need no coordination among the ranks.
 */
class AppendWriter {
  public:
  static void write(const async::ExecInfo& info, const instructions::FileAppendWrite& write);
};

} // namespace seissol::io::writer::file

#endif // SEISSOL_SRC_CORE_IO_WRITER_FILE_APPENDWRITER_H_
