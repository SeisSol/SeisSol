// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "Scratchpads.h"

#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Typedefs.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "GeneratedCode/tensor.h"
#include "Kernels/Precision.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Solver/Solver.h"

#include <algorithm>
#include <cstddef>
#include <unordered_set>

namespace seissol::tensor {
struct Iane;
struct Qext;
struct dQext;
struct dQane;
struct Zinv;
struct sourceI;
struct transport;
} // namespace seissol::tensor

namespace seissol::initializer::internal {

void deriveRequiredScratchpadMemoryForWp(bool plasticity, LTS::Storage& ltsStorage) {
  constexpr size_t TotalDerivativesSize = kernels::Solver::DerivativesSize;
  constexpr size_t NodalDisplacementsSize = tensor::averageNormalDisplacement::size();

  for (auto& layer : ltsStorage.leaves(Ghost)) {

    const auto* cellInformation = layer.var<LTS::CellInformation>();

    // look at const pointers (instead of non-const) to make clang-tidy happy
    std::unordered_set<const real*> registry{};
    auto* faceNeighbors = layer.var<LTS::FaceNeighborsDevice>();

    std::size_t derivativesCounter{0};
    std::size_t integratedDofsCounterLocal{0};
    std::size_t integratedDofsCounterNeighbor{0};
    std::size_t nodalDisplacementsCounter{0};
    std::size_t analyticCounter = 0;
    std::size_t numPlasticCells = 0;

    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      const bool needsScratchMemForDerivatives =
          !cellInformation[cell].ltsSetup.hasBuffer(BufferType::Derivatives);
      const bool needsScratchMemForStepIntegral =
          !cellInformation[cell].ltsSetup.hasBuffer(BufferType::StepIntegrals);
      if (needsScratchMemForDerivatives) {
        ++derivativesCounter;
      }
      if (needsScratchMemForStepIntegral) {
        ++integratedDofsCounterLocal;
      }

      // include data provided by ghost layers
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {

        const real* neighborBuffer = faceNeighbors[cell][face];

        // check whether a neighbor element idofs has not been counted twice
        if ((registry.find(neighborBuffer) == registry.end())) {

          // maybe, because of BCs, a pointer can be a nullptr, i.e. skip it
          if (neighborBuffer != nullptr) {
            if (cellInformation[cell].faceTypes[face] == FaceType::Regular) {

              const bool isNeighbProvidesDerivatives =
                  cellInformation[cell].ltsSetup.neighborBuffer(face) == BufferType::Derivatives;
              if (isNeighbProvidesDerivatives) {
                ++integratedDofsCounterNeighbor;
              }
              registry.insert(neighborBuffer);
            }
          }
        }

        if (cellInformation[cell].faceTypes[face] == FaceType::FreeSurfaceGravity) {
          ++nodalDisplacementsCounter;
        }

        if (cellInformation[cell].faceTypes[face] == FaceType::Analytical) {
          ++analyticCounter;
        }

        if (cellInformation[cell].plasticityEnabled) {
          ++numPlasticCells;
        }
      }
    }

    const auto integratedDofsCounter =
        std::max(integratedDofsCounterLocal, integratedDofsCounterNeighbor);

    layer.setEntrySize<LTS::IntegratedDofsScratch>(integratedDofsCounter *
                                                   kernels::Solver::IntegralsSize * sizeof(real));
    layer.setEntrySize<LTS::DerivativesScratch>(derivativesCounter * TotalDerivativesSize *
                                                sizeof(real));
    layer.setEntrySize<LTS::NodalAvgDisplacements>(nodalDisplacementsCounter *
                                                   NodalDisplacementsSize * sizeof(real));

    if constexpr (Config::Solver == SolverType::LinearCKAnelastic) {
      layer.setEntrySize<LTS::IDofsAneScratch>(layer.size() * kernels::size<tensor::Iane>() *
                                               sizeof(real));
      layer.setEntrySize<LTS::DerivativesExtScratch>(
          layer.size() * (kernels::size<tensor::dQext>(1) + kernels::size<tensor::dQext>(2)) *
          sizeof(real));
      layer.setEntrySize<LTS::DerivativesAneScratch>(
          layer.size() * (kernels::size<tensor::dQane>(1) + kernels::size<tensor::dQane>(2)) *
          sizeof(real));
      layer.setEntrySize<LTS::DofsExtScratch>(layer.size() * kernels::size<tensor::Qext>() *
                                              sizeof(real));
    }

    layer.setEntrySize<LTS::AnalyticScratch>(analyticCounter * tensor::INodal::size() *
                                             sizeof(real));

    if constexpr (Config::Solver == SolverType::NonLinearCK) {
      layer.setEntrySize<LTS::SourceIntegralsScratch>(
          layer.size() * kernels::size<tensor::sourceI>() * sizeof(real));
      layer.setEntrySize<LTS::TransportScratch>(
          layer.size() * kernels::familySize<tensor::transport>() * sizeof(real));
    }

    if (plasticity) {
      layer.setEntrySize<LTS::FlagScratch>(numPlasticCells * sizeof(unsigned));
      layer.setEntrySize<LTS::QStressNodalScratch>(numPlasticCells * tensor::QStressNodal::Size *
                                                   sizeof(real));
    }

    if constexpr (Config::MaterialType == model::MaterialType::Poroelastic) {
      layer.setEntrySize<LTS::ZinvExtra>(layer.size() * kernels::familySize<tensor::Zinv>() *
                                         sizeof(real));
    }
  }
}

void deriveRequiredScratchpadMemoryForDr(DynamicRupture::Storage& drStorage) {
  constexpr size_t IdofsSize = tensor::I::size() * sizeof(real);
  for (auto& layer : drStorage.leaves()) {
    const auto layerSize = layer.size();
    layer.setEntrySize<DynamicRupture::IdofsPlusOnDevice>(IdofsSize * layerSize);
    layer.setEntrySize<DynamicRupture::IdofsMinusOnDevice>(IdofsSize * layerSize);
  }
}

} // namespace seissol::initializer::internal
