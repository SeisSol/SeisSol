// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_CORE_PARALLEL_OPENMP_H_
#define SEISSOL_SRC_CORE_PARALLEL_OPENMP_H_

#include <cstddef>
namespace seissol {

/// What SeisSol asks of the OpenMP runtime. In a build without OpenMP, there is one thread, with
/// the id 0.
class OpenMP {
  public:
  static bool enabled();
  static std::size_t threadId();
  /// The most threads that a parallel region started here gets; not how many there are in the
  /// current one.
  static std::size_t threadCount();
};

} // namespace seissol
#endif // SEISSOL_SRC_CORE_PARALLEL_OPENMP_H_
