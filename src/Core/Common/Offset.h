// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_COMMON_OFFSET_H_
#define SEISSOL_SRC_CORE_COMMON_OFFSET_H_

#include <cstddef>

namespace seissol {

// NOLINTBEGIN(bugprone-macro-parentheses)

// IMPORTANT: these macros use member names directly; and thus cannot be safeguarded by parentheses.
// They count in the type `real` of the scope they are expanded in, e.g. the reals of the
// configuration of a kernel.

#define SEISSOL_STRINGIFY_INTERNAL(x) #x
#define SEISSOL_STRINGIFY(x) SEISSOL_STRINGIFY_INTERNAL(x)

#define SEISSOL_OFFSET(type, member) (offsetof(type, member) / sizeof(real))

#define SEISSOL_OFFSET_ASSERT(type, member)                                                        \
  static_assert(offsetof(type, member) % sizeof(real) == 0,                                        \
                "Offset not compatible with the given real type. Type: " SEISSOL_STRINGIFY(        \
                    type) " . Member: " SEISSOL_STRINGIFY(member));

// NOLINTEND(bugprone-macro-parentheses)

} // namespace seissol

#endif // SEISSOL_SRC_CORE_COMMON_OFFSET_H_
