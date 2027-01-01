// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_CORE_MEMORY_GLOBALDATA_H_
#define SEISSOL_SRC_CORE_MEMORY_GLOBALDATA_H_

#include "Core/Memory/Typedefs.h"
#include "MemoryAllocator.h"

namespace seissol::initializer {

namespace matrixmanip {
/// Reads the pool of the global data (see GlobalData) from its image in the binary, which takes
/// neither an allocation nor a copy.
struct OnHost {
  template <typename Cfg>
  static GlobalData<Cfg> pool(memory::ManagedAllocator& allocator, memory::Memkind memkind);
};

/// Reads the pool of the global data from a copy of its image, in memory of the given kind that
/// belongs to the allocator: one allocation and one copy, whatever the pool contains.
struct OnDevice {
  template <typename Cfg>
  static GlobalData<Cfg> pool(memory::ManagedAllocator& allocator, memory::Memkind memkind);
};
} // namespace matrixmanip

/// Sets up the global data of a configuration on the pool that the policy gives
/// (matrixmanip::OnHost or matrixmanip::OnDevice).
template <typename MatrixManipPolicyT>
struct GlobalDataInitializer {
  template <typename Cfg>
  static void init(GlobalData<Cfg>& globalData,
                   memory::ManagedAllocator& memoryAllocator,
                   enum memory::Memkind memkind);
};

using GlobalDataInitializerOnHost = GlobalDataInitializer<matrixmanip::OnHost>;
using GlobalDataInitializerOnDevice = GlobalDataInitializer<matrixmanip::OnDevice>;
} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_MEMORY_GLOBALDATA_H_
