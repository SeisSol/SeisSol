// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_EXPR_DEVICESETUP_H_
#define SEISSOL_TESTS_EXPR_DEVICESETUP_H_

#include "Expr/Backend.h"

#ifdef ACL_DEVICE
#include <Device/device.h>
#endif

namespace seissol::expr::test {

/// Whether `kind` is the backend of a device.
inline bool isDevice(BackendKind kind) {
  return kind != BackendKind::Interpreter && kind != BackendKind::RtcCpu;
}

#ifdef ACL_DEVICE
/// The device of the tests, set up at the first call.
inline ::device::AbstractAPI& deviceApi() {
  static const bool Initialized = [] {
    const auto& device = ::device::DeviceInstance::instance();
    device.api().setDevice(0);
    device.api().initialize();
    return true;
  }();
  static_cast<void>(Initialized);
  return ::device::DeviceInstance::instance().api();
}
#endif

/// The options of a kernel of the backend `kind`: a device compiles it for its default stream, the
/// queue that SYCL needs for it.
inline BackendOptions optionsFor(BackendKind kind) {
  BackendOptions options;
  options.quiet = true;
  options.preferred = kind;
#ifdef ACL_DEVICE
  if (isDevice(kind)) {
    options.deviceQueue = deviceApi().getDefaultStream();
  }
#endif
  return options;
}

} // namespace seissol::expr::test

#endif // SEISSOL_TESTS_EXPR_DEVICESETUP_H_
