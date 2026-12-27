// SPDX-FileCopyrightText: 2024 SeisSol Group
// SPDX-FileCopyrightText: 2023 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_GEOMETRY_PARTITIONINGLIB_H_
#define SEISSOL_SRC_CORE_GEOMETRY_PARTITIONINGLIB_H_

#include <PUML/Partition.h>
#include <string_view>

namespace seissol {

/// The partitioner with the name `partitioningLib`; for `Default`, the first of ParMETIS, PT-Scotch
/// and ParHIP that the build has. A name it does not know, or whose library the build lacks, gives
/// `None`, which leaves every cell on the rank that has read it.
PUML::PartitionerType toPartitionerType(std::string_view partitioningLib);
std::string_view toStringView(PUML::PartitionerType type);

} // namespace seissol

#endif // SEISSOL_SRC_CORE_GEOMETRY_PARTITIONINGLIB_H_
