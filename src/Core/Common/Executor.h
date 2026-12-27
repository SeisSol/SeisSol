// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_COMMON_EXECUTOR_H_
#define SEISSOL_SRC_CORE_COMMON_EXECUTOR_H_

namespace seissol {

/// Where some work runs, or where the data it takes live: on the host or on the device. A build
/// without a device has the host only (see executorEnabled()).
enum class Executor { Host, Device };

constexpr auto executorEnabled([[maybe_unused]] Executor executor) -> bool {
#ifdef ACL_DEVICE
  return true;
#else
  return executor == Executor::Host;
#endif
}

} // namespace seissol

#endif // SEISSOL_SRC_CORE_COMMON_EXECUTOR_H_
