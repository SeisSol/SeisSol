// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Expr/ScratchFile.h"

#include <filesystem>
#include <stdlib.h> // NOLINT(modernize-deprecated-headers)
#include <string>
#include <system_error>
#include <unistd.h>

#ifdef __linux__
#include <sys/mman.h>
#endif

namespace seissol::expr {

ScratchFile::ScratchFile(Place place) {
#ifdef __linux__
  if (place == Place::Memory) {
    descriptor_ = memfd_create("seissol-expr", 0);
    if (descriptor_ >= 0) {
      path_ = "/proc/self/fd/" + std::to_string(descriptor_);
      return;
    }
  }
#endif
  // a directory, which nobody else can write to: linkers do not write into a file that is there,
  // they put another one in its place
  std::error_code error;
  std::string directory =
      (std::filesystem::temp_directory_path(error) / "seissol-expr-XXXXXX").string();
  if (!error && mkdtemp(directory.data()) != nullptr) {
    directory_ = directory;
    path_ = directory_ + "/kernel";
  }
}

ScratchFile::~ScratchFile() {
  if (descriptor_ >= 0) {
    close(descriptor_);
  }
  if (!directory_.empty()) {
    std::error_code ignored;
    std::filesystem::remove_all(directory_, ignored);
  }
}

} // namespace seissol::expr
