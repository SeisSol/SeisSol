// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_EXPR_SCRATCHFILE_H_
#define SEISSOL_SRC_EXPR_SCRATCHFILE_H_

#include <cstdint>
#include <string>

namespace seissol::expr {

/// A file for what this process hands to a compiler, or loads from it. It goes with the object,
/// which has to outlive a library loaded from it: dlopen() tells libraries apart by their paths,
/// and the path of a file in memory is free for the next one then. It would hand back the library
/// before, silently, and the second kernel would compute what the first one does.
class ScratchFile {
  public:
  enum class Place : std::uint8_t {
    /// In memory, where the system has such files (Linux). It has no name in any file system then:
    /// the ranks of a node cannot collide, and no shared file system gets their files all at once.
    Memory,
    /// In a directory of its own below the one for temporary files (TMPDIR).
    TemporaryDirectory
  };

  explicit ScratchFile(Place place = Place::Memory);
  ~ScratchFile();
  ScratchFile(const ScratchFile&) = delete;
  ScratchFile(ScratchFile&&) = delete;
  ScratchFile& operator=(const ScratchFile&) = delete;
  ScratchFile& operator=(ScratchFile&&) = delete;

  /// Where this process and those it starts find the file; empty if the system gave none.
  [[nodiscard]] const std::string& path() const { return path_; }

  private:
  std::string path_;
  /// of a file in memory
  int descriptor_{-1};
  /// of a file that is not in memory
  std::string directory_;
};

} // namespace seissol::expr

#endif // SEISSOL_SRC_EXPR_SCRATCHFILE_H_
