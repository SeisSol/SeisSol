// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_COMMON_FROMCHARS_H_
#define SEISSOL_SRC_COMMON_FROMCHARS_H_

#include <charconv>

namespace seissol {

/// std::from_chars for a number in binary64, `format` being general or hex: the nearest double,
/// whatever the locale. libc++, the C++ library of macOS, has it from LLVM 20 on only.
std::from_chars_result fromChars(const char* first,
                                 const char* last,
                                 double& value,
                                 std::chars_format format = std::chars_format::general);

/// The same by strtod in the C locale: what fromChars() is where the library has no such function.
std::from_chars_result fromCharsByStrtod(const char* first,
                                         const char* last,
                                         double& value,
                                         std::chars_format format = std::chars_format::general);

} // namespace seissol

#endif // SEISSOL_SRC_COMMON_FROMCHARS_H_
