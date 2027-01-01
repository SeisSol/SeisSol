// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "CrashHint.h"

#include <atomic>

// Windows has no signals that utils catches (see utils/crash.h), so that no crash asks for a hint
#ifndef _WIN32
#include <cstring>
#include <initializer_list>
#include <unistd.h>
#endif

namespace seissol::monitoring {

namespace {
// for the whole process rather than for a thread: the library may crash on a thread of its own
// NOLINTNEXTLINE(cppcoreguidelines-avoid-non-const-global-variables)
std::atomic<const char*> current{nullptr};
} // namespace

CrashHint::CrashHint(const char* text) : outer_(current.exchange(text)) {}

CrashHint::~CrashHint() { current.store(outer_); }

void writeCrashHint() {
#ifndef _WIN32
  const char* text = current.load();
  if (text == nullptr) {
    return;
  }
  for (const char* part : {"Hint: ", text, "\n"}) {
    if (::write(STDERR_FILENO, part, std::strlen(part)) < 0) {
      return;
    }
  }
#endif
}

} // namespace seissol::monitoring
