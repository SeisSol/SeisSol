// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_IO_WRITER_FILE_RUNFILES_H_
#define SEISSOL_SRC_IO_WRITER_FILE_RUNFILES_H_

#include <string>
#include <unordered_set>

namespace seissol::io::writer::file {

/**
 * @brief The files the outputs of this run have written, remembered from one write to the next.
 *
 * A run owns its output files. The first time it writes one, the file is created anew; later
 * writes of the same run open it again to append. What an earlier run left under that name is
 * replaced by a fresh run. A run that resumes from a checkpoint keeps it instead, under a backup
 * name, since it holds the output up to the checkpoint that the resumed run does not write again.
 */
struct RunFiles {
  bool resumed{false};
  std::unordered_set<std::string> written;

  /**
   * @brief Records that this run writes @p name , and says whether that is the first time.
   */
  bool firstWrite(const std::string& name) { return written.insert(name).second; }
};

/**
 * @brief Moves an existing file @p name out of the way, to a name carrying the time of the move.
 *
 * Meant to be called on one rank only, before the file is created anew. An Xdmf file refers to its
 * data by their names. So once it is moved, it refers to the backups of those data files that have
 * been moved as well; the output that replaces it writes them first.
 */
void backUpFile(const std::string& name);

} // namespace seissol::io::writer::file

#endif // SEISSOL_SRC_IO_WRITER_FILE_RUNFILES_H_
