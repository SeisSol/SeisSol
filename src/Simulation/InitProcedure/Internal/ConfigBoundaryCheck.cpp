// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "ConfigBoundaryCheck.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MaterialType.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/MPI.h"
#include "Features/DynamicRupture/Solver/FaultConfigBoundary.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Solver/ConfigBoundary.h"

#include <cstddef>
#include <cstdint>
#include <mpi.h>
#include <sstream>
#include <string>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer::internal {

namespace {

constexpr std::uint32_t AnyFace = 1;
constexpr std::uint32_t DynamicRuptureFace = 2;

/// The faces between the cells of each pair of configurations, as a bit set of the kinds above,
/// indexed by the configuration of the cell times the number of configurations plus the one of
/// the neighbor; the same on all ranks.
std::vector<std::uint32_t> collectConfigBoundaries(LTS::Storage& storage) {
  const auto configCount = builtConfigCount();
  std::vector<std::uint32_t> boundaries(configCount * configCount);

  for (auto& layer : storage.leaves(Ghost)) {
    const auto config = layer.getIdentifier().config;
    const auto* cellInformation = layer.var<LTS::CellInformation>();
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        // without a neighbor, the face has no configuration on the other side
        const auto neighborConfig = cellInformation[cell].neighborConfigIds[face];
        if (neighborConfig == config || neighborConfig >= configCount) {
          continue;
        }
        auto& boundary = boundaries[config * configCount + neighborConfig];
        // the variants of a configuration are different ones to a fault
        if (cellInformation[cell].faceTypes[face] == FaceType::DynamicRupture) {
          boundary |= DynamicRuptureFace;
        }
        // a variant of the configuration reads the cell as it is (kernels::traceCompatible)
        if (!kernels::traceCompatible(config, neighborConfig)) {
          boundary |= AnyFace;
        }
      }
    }
  }

  Mpi::mpi.allreduceContainer(boundaries, MPI_BOR);
  return boundaries;
}

/// Why no fault can lie between cells of the configurations `first` and `second`, which are
/// different; empty if one can.
std::string obstacleToFault(ConfigId first, ConfigId second) {
  for (const auto config : {first, second}) {
    const bool supported = dispatchConfig(
        config, [](auto cfg) { return model::MaterialOf<decltype(cfg)>::SupportsDR; });
    if (!supported) {
      return "a fault needs a solid on both sides";
    }
  }
  if (dr::faultConvertible(first, second)) {
    return isDeviceOn() && !dr::deviceFaultConvertible(first, second)
               ? "their conversion is generated for GPUs with TensorForge only"
               : "";
  }
  if (configValue(first).numSimulations != configValue(second).numSimulations) {
    return "they fuse a different number of simulations";
  }
  return "the conversion of their traces is not generated";
}

} // namespace

void checkConfigBoundaries(LTS::Storage& storage) {
  const auto boundaries = collectConfigBoundaries(storage);
  const auto configCount = builtConfigCount();

  std::stringstream problems;
  std::size_t problemCount = 0;
  for (ConfigId first = 0; first < configCount; ++first) {
    for (ConfigId second = first + 1; second < configCount; ++second) {
      const auto boundary =
          boundaries[first * configCount + second] | boundaries[second * configCount + first];
      if (boundary == 0) {
        continue;
      }

      const auto& firstValue = configValue(first);
      const auto& secondValue = configValue(second);
      const auto pair = "between " + configName(firstValue) + " and " + configName(secondValue);
      // the cells of any two materials of the families can be face neighbors (see
      // model::coupledGodunov)
      const bool sameSimulations = firstValue.numSimulations == secondValue.numSimulations;
      const bool convertible =
          kernels::convertible(first, second) && kernels::convertible(second, first);
      if ((boundary & AnyFace) != 0 && baseConfig(first) == baseConfig(second)) {
        // the companions of a configuration read its traces as they are, which needs the same
        // traces of the time derivatives (MATERIAL_NARROW_DERIVATIVES=ON)
        ++problemCount;
        problems << "\n  faces " << pair
                 << ": the traces of their time derivatives differ (MATERIAL_NARROW_DERIVATIVES)";
      }
      if ((boundary & AnyFace) != 0 && !sameSimulations) {
        ++problemCount;
        problems << "\n  faces " << pair << ": they fuse a different number of simulations";
      }
      if ((boundary & AnyFace) != 0 && sameSimulations && baseConfig(first) != baseConfig(second) &&
          !convertible) {
        ++problemCount;
        problems << "\n  faces " << pair << ": no conversion between them";
      }
      if ((boundary & DynamicRuptureFace) != 0) {
        const auto obstacle = obstacleToFault(first, second);
        if (!obstacle.empty()) {
          ++problemCount;
          problems << "\n  dynamic rupture faces " << pair << ": " << obstacle;
        }
      }
      if ((boundary & AnyFace) != 0 && isDeviceOn() && sameSimulations && convertible &&
          !(kernels::deviceConvertible(first, second) &&
            kernels::deviceConvertible(second, first))) {
        ++problemCount;
        problems << "\n  faces " << pair
                 << ": their conversion is generated for GPUs with TensorForge only";
      }
    }
  }

  if (problemCount > 0) {
    logError() << "Some faces between cells of different configurations cannot be computed:"
               << problems.str();
  }
}

} // namespace seissol::initializer::internal
