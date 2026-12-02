// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Typedefs.h"
#include "Core/Kernels/BatchRecorders/Recorders.h"
#include "Core/Memory/Batch/Condition.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "Kernels/Precision.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Solver/Solver.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <vector>
#include <yateto.h>

using namespace seissol::initializer;
using namespace seissol::recording;

namespace seissol::tensor {
struct Qane;
struct Qext;
struct dQane;
struct dQext;
struct Zinv;
} // namespace seissol::tensor

// NOLINTBEGIN (-misc-const-correctness)

void LocalIntegrationRecorder::record(LTS::Layer& layer) {
  setUpContext(layer);
  idofsAddressRegistry_.clear();

  recordTimeAndVolumeIntegrals();
  recordFreeSurfaceGravityBc();
  recordDirichletBc();
  recordAnalyticalBc(layer);
  recordLocalFluxIntegral();
  recordDisplacements();
}

void LocalIntegrationRecorder::recordTimeAndVolumeIntegrals() {
  real* integratedDofsScratch =
      static_cast<real*>(currentLayer_->var<LTS::IntegratedDofsScratch>(AllocationPlace::Device));
  real* derivativesScratch =
      static_cast<real*>(currentLayer_->var<LTS::DerivativesScratch>(AllocationPlace::Device));

  const auto size = currentLayer_->size();
  if (size > 0) {
    std::vector<real*> dofsPtrs(size, nullptr);
    std::vector<real*> integralsPtrs(size, nullptr);
    std::vector<real*> sourceIntegralsPtrs(size, nullptr);
    std::vector<real*> transportPtrs(size, nullptr);
    std::vector<real*> dofsAnePtrs(size, nullptr);
    std::vector<real*> dofsExtPtrs(size, nullptr);
    std::vector<real*> localPtrs(size, nullptr);
    std::vector<real*> idofsPtrs;
    std::vector<real*> idofsAnePtrs(size, nullptr);
    std::vector<real*> derivativesAnePtrs(size, nullptr);
    std::vector<real*> derivativesExtPtrs(size, nullptr);
    std::vector<real*> ltsBuffers;
    std::vector<real*> idofsForLtsBuffers;
    std::vector<real*> zinvExtraPtrs(size, nullptr);

    idofsPtrs.reserve(size);
    dQPtrs_.resize(size);

    real** derivatives = currentLayer_->var<LTS::DerivativesDevice>();
    real** stepIntegrals = currentLayer_->var<LTS::StepIntegralsDevice>();
    real** accumulatedIntegrals = currentLayer_->var<LTS::AccumulatedIntegralsDevice>();

    for (unsigned cell = 0; cell < size; ++cell) {
      auto data = currentLayer_->cellRef(cell, AllocationPlace::Device);
      auto dataHost = currentLayer_->cellRef(cell, AllocationPlace::Host);

      // dofs
      dofsPtrs[cell] = static_cast<real*>(data.get<LTS::Dofs>());
      integralsPtrs[cell] = static_cast<real*>(data.get<LTS::Integrals>());

      if constexpr (Config::Solver == SolverType::NonLinearCK) {
        auto* sourceIntegrals =
            currentLayer_->var<LTS::SourceIntegralsScratch>(AllocationPlace::Device);
        sourceIntegralsPtrs[cell] =
            static_cast<real*>(sourceIntegrals) + kernels::size<tensor::sourceI>() * cell;
        auto* transport = currentLayer_->var<LTS::TransportScratch>(AllocationPlace::Device);
        transportPtrs[cell] =
            static_cast<real*>(transport) + kernels::familySize<tensor::transport>() * cell;
      }

      // idofs
      real* nextIdofPtr = &integratedDofsScratch[integratedDofsAddressCounter_];
      const bool hasStepIntegrals =
          dataHost.get<LTS::CellInformation>().ltsSetup.hasBuffer(BufferType::StepIntegrals);
      const bool hasAccumulatedIntegrals =
          dataHost.get<LTS::CellInformation>().ltsSetup.hasBuffer(BufferType::AccumulatedIntegrals);

      // we always need space for the step integral right now

      real* stepPtr = nullptr;
      if (hasStepIntegrals) {
        stepPtr = stepIntegrals[cell];
      } else {
        stepPtr = nextIdofPtr;
        integratedDofsAddressCounter_ += kernels::Solver::IntegralsSize;
      }

      idofsPtrs.push_back(stepPtr);
      idofsAddressRegistry_[cell] = stepPtr;

      if (hasAccumulatedIntegrals) {
        ltsBuffers.push_back(accumulatedIntegrals[cell]);
        idofsForLtsBuffers.push_back(stepPtr);
      }

      // derivatives
      const bool isDerivativesProvided =
          dataHost.get<LTS::CellInformation>().ltsSetup.hasBuffer(BufferType::Derivatives);
      if (isDerivativesProvided) {
        dQPtrs_[cell] = derivatives[cell];

      } else {
        dQPtrs_[cell] = &derivativesScratch[derivativesAddressCounter_];
        derivativesAddressCounter_ += seissol::kernels::Solver::DerivativesSize;
      }

      // stars
      localPtrs[cell] = reinterpret_cast<real*>(&data.get<LTS::LocalIntegration>());
      if constexpr (Config::Solver == SolverType::LinearCKAnelastic) {
        auto* dofsAne = currentLayer_->var<LTS::DofsAne>(AllocationPlace::Device);
        dofsAnePtrs[cell] = dofsAne[cell];

        auto* idofsAne = currentLayer_->var<LTS::IDofsAneScratch>(AllocationPlace::Device);
        idofsAnePtrs[cell] = static_cast<real*>(idofsAne) + kernels::size<tensor::Iane>() * cell;

        auto* derivativesExt =
            currentLayer_->var<LTS::DerivativesExtScratch>(AllocationPlace::Device);
        derivativesExtPtrs[cell] =
            static_cast<real*>(derivativesExt) +
            (kernels::size<tensor::dQext>(1) + kernels::size<tensor::dQext>(2)) * cell;

        auto* derivativesAne =
            currentLayer_->var<LTS::DerivativesAneScratch>(AllocationPlace::Device);
        derivativesAnePtrs[cell] =
            static_cast<real*>(derivativesAne) +
            (kernels::size<tensor::dQane>(1) + kernels::size<tensor::dQane>(2)) * cell;

        auto* dofsExt = currentLayer_->var<LTS::DofsExtScratch>(AllocationPlace::Device);
        dofsExtPtrs[cell] = static_cast<real*>(dofsExt) + kernels::size<tensor::Qext>() * cell;
      }
      if constexpr (Config::MaterialType == model::MaterialType::Poroelastic) {
        auto* zinvExtraPtr = currentLayer_->var<LTS::ZinvExtra>(AllocationPlace::Device);
        zinvExtraPtrs[cell] = zinvExtraPtr + kernels::familySize<tensor::Zinv>() * cell;
      }
    }
    // just to be sure that we took all branches while filling in idofsPtrs vector
    assert(dofsPtrs.size() == idofsPtrs.size());

    const ConditionalKey key(KernelNames::Time || KernelNames::Volume);
    checkKey(key);

    (*currentTable_)[key].set(inner_keys::Wp::Id::Dofs, dofsPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::Integrals, integralsPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::LocalIntegrationData, localPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::Idofs, idofsPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::Derivatives, dQPtrs_);

    if constexpr (Config::Solver == SolverType::NonLinearCK) {
      (*currentTable_)[key].set(inner_keys::Wp::Id::SourceIntegrals, sourceIntegralsPtrs);
      (*currentTable_)[key].set(inner_keys::Wp::Id::Transport, transportPtrs);
    }

    if (!idofsForLtsBuffers.empty()) {
      const ConditionalKey key(*KernelNames::Time, *ComputationKind::WithLtsBuffers);

      (*currentTable_)[key].set(inner_keys::Wp::Id::Buffers, ltsBuffers);
      (*currentTable_)[key].set(inner_keys::Wp::Id::Idofs, idofsForLtsBuffers);
    }

    if constexpr (Config::Solver == SolverType::LinearCKAnelastic) {
      (*currentTable_)[key].set(inner_keys::Wp::Id::DofsAne, dofsAnePtrs);
      (*currentTable_)[key].set(inner_keys::Wp::Id::DofsExt, dofsExtPtrs);
      (*currentTable_)[key].set(inner_keys::Wp::Id::IdofsAne, idofsAnePtrs);
      (*currentTable_)[key].set(inner_keys::Wp::Id::DerivativesAne, derivativesAnePtrs);
      (*currentTable_)[key].set(inner_keys::Wp::Id::DerivativesExt, derivativesExtPtrs);
    }
    if constexpr (Config::MaterialType == model::MaterialType::Poroelastic) {
      (*currentTable_)[key].set(inner_keys::Wp::Id::ZinvExtra, zinvExtraPtrs);
    }
  }
}

void LocalIntegrationRecorder::recordLocalFluxIntegral() {
  const auto size = currentLayer_->size();
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    std::vector<real*> idofsPtrs;
    std::vector<real*> dofsPtrs;
    std::vector<real*> localPtrs;
    std::vector<real*> neighborPtrs;

    std::vector<real*> dofsExtPtrs;

    idofsPtrs.reserve(size);
    dofsPtrs.reserve(size);
    localPtrs.reserve(size);

    for (std::size_t cell = 0; cell < size; ++cell) {
      auto data = currentLayer_->cellRef(cell, AllocationPlace::Device);
      auto dataHost = currentLayer_->cellRef(cell, AllocationPlace::Host);

      // no element local contribution in the case of dynamic rupture boundary conditions
      if (dataHost.get<LTS::CellInformation>().faceTypes[face] != FaceType::DynamicRupture) {
        idofsPtrs.push_back(idofsAddressRegistry_[cell]);
        dofsPtrs.push_back(static_cast<real*>(data.get<LTS::Dofs>()));
        localPtrs.push_back(reinterpret_cast<real*>(&data.get<LTS::LocalIntegration>()));
        if constexpr (Config::Solver == SolverType::NonLinearCK) {
          // The dissipation of a face is the second matrix of its pair, and
          // that one sits with the neighbouring integration data.
          neighborPtrs.push_back(reinterpret_cast<real*>(&data.get<LTS::NeighboringIntegration>()));
        }
        if constexpr (Config::Solver == SolverType::LinearCKAnelastic) {
          auto* dofsExt = currentLayer_->var<LTS::DofsExtScratch>(AllocationPlace::Device);
          dofsExtPtrs.push_back(static_cast<real*>(dofsExt) + kernels::size<tensor::Qext>() * cell);
        }
      }
    }

    // NOTE: we can check any container, but we must check that a set is not empty!
    if (!dofsPtrs.empty()) {
      const ConditionalKey key(*KernelNames::LocalFlux, !FaceKinds::DynamicRupture, face);
      checkKey(key);
      (*currentTable_)[key].set(inner_keys::Wp::Id::Idofs, idofsPtrs);
      (*currentTable_)[key].set(inner_keys::Wp::Id::Dofs, dofsPtrs);
      (*currentTable_)[key].set(inner_keys::Wp::Id::LocalIntegrationData, localPtrs);
      if constexpr (Config::Solver == SolverType::LinearCKAnelastic) {
        (*currentTable_)[key].set(inner_keys::Wp::Id::DofsExt, dofsExtPtrs);
      }
      if constexpr (Config::Solver == SolverType::NonLinearCK) {
        (*currentTable_)[key].set(inner_keys::Wp::Id::NeighborIntegrationData, neighborPtrs);
      }
    }
  }
}

void LocalIntegrationRecorder::recordDisplacements() {
  auto* faceDisplacements = currentLayer_->var<LTS::FaceDisplacementsDevice>();
  std::array<std::vector<real*>, Cell::NumFaces> iVelocitiesPtrs{{}};
  std::array<std::vector<real*>, Cell::NumFaces> displacementsPtrs{};

  const auto size = currentLayer_->size();
  for (std::size_t cell = 0; cell < size; ++cell) {
    auto dataHost = currentLayer_->cellRef(cell, AllocationPlace::Host);

    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      auto isRequired = faceDisplacements[cell][face] != nullptr;
      auto notFreeSurfaceGravity =
          dataHost.get<LTS::CellInformation>().faceTypes[face] != FaceType::FreeSurfaceGravity;

      if (isRequired && notFreeSurfaceGravity) {
        auto iview = init::I::view::create(idofsAddressRegistry_[cell]);
        // gpu_addVelocity reads the three integrated velocities as consecutive columns of I,
        // starting at this pointer. Where they start depends on the equation (column 6 for the
        // elastic ones, column 1 for the acoustic ones); a wrong column reads other quantities or,
        // past the last one, the integrals of other cells, without any error at runtime.
        static_assert(model::MaterialT::VelocityOffset + Cell::Dim <=
                      tensor::I::Shape[multisim::BasisFunctionDimension + 1]);
        iVelocitiesPtrs[face].push_back(
            &multisim::multisimWrap(iview, 0, 0, model::MaterialT::VelocityOffset));
        displacementsPtrs[face].push_back(faceDisplacements[cell][face]);
      }
    }
  }

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    if (!displacementsPtrs[face].empty()) {
      const ConditionalKey key(*KernelNames::FaceDisplacements, *ComputationKind::None, face);
      checkKey(key);
      (*currentTable_)[key].set(inner_keys::Wp::Id::Ivelocities, iVelocitiesPtrs[face]);
      (*currentTable_)[key].set(inner_keys::Wp::Id::FaceDisplacement, displacementsPtrs[face]);
    }
  }
}

void LocalIntegrationRecorder::recordFreeSurfaceGravityBc() {
  const auto size = currentLayer_->size();
  constexpr size_t NodalAvgDisplacementsSize = tensor::averageNormalDisplacement::size();

  real* nodalAvgDisplacements =
      static_cast<real*>(currentLayer_->var<LTS::NodalAvgDisplacements>(AllocationPlace::Device));

  if (size > 0) {
    std::array<std::vector<unsigned>, Cell::NumFaces> cellIndices{};
    std::array<std::vector<real*>, Cell::NumFaces> nodalAvgDisplacementsPtrs{};
    std::array<std::vector<real*>, Cell::NumFaces> displacementsPtrs{};

    std::array<std::vector<real*>, 4> derivatives{};
    std::array<std::vector<real*>, 4> dofsPtrs{};
    std::array<std::vector<real*>, 4> neighPtrs{};
    std::array<std::vector<real*>, 4> t{};
    std::array<std::vector<real*>, 4> tInv{};
    std::array<std::vector<real*>, 4> fsgdata{};

    std::array<std::vector<double>, 4> invImpedances{};

    std::array<std::size_t, Cell::NumFaces> counter{};

    size_t nodalAvgDisplacementsCounter{0};

    for (std::size_t cell = 0; cell < size; ++cell) {
      auto data = currentLayer_->cellRef(cell, AllocationPlace::Device);
      auto dataHost = currentLayer_->cellRef(cell, AllocationPlace::Host);

      for (std::size_t face = 0; face < 4; ++face) {
        if (dataHost.get<LTS::CellInformation>().faceTypes[face] == FaceType::FreeSurfaceGravity) {
          assert(dataHost.get<LTS::FaceDisplacementsDevice>()[face] != nullptr);
          cellIndices[face].push_back(cell);

          derivatives[face].push_back(dQPtrs_[cell]);
          dofsPtrs[face].push_back(static_cast<real*>(data.get<LTS::Dofs>()));
          neighPtrs[face].push_back(
              reinterpret_cast<real*>(&data.get<LTS::NeighboringIntegration>()));
          displacementsPtrs[face].push_back(dataHost.get<LTS::FaceDisplacementsDevice>()[face]);
          t[face].push_back(dataHost.get<LTS::BoundaryMappingDevice>()[face].dataT);
          tInv[face].push_back(dataHost.get<LTS::BoundaryMappingDevice>()[face].dataTinv);

          real* displ{&nodalAvgDisplacements[nodalAvgDisplacementsCounter]};
          nodalAvgDisplacementsPtrs[face].push_back(displ);
          nodalAvgDisplacementsCounter += NodalAvgDisplacementsSize;

          fsgdata[face].push_back(dataHost.get<LTS::BoundaryMappingDevice>()[face].fsgData);

          const auto rho = dataHost.get<LTS::Material>().local->getDensity();
          const auto lambda = dataHost.get<LTS::Material>().local->getLambdaBar();

          auto* fsgdataPtrHost = dataHost.get<LTS::BoundaryMapping>()[face].fsgData;

          fsgdataPtrHost[0] = 1.0 / std::sqrt(rho * lambda);
          fsgdataPtrHost[1] = rho * g_;
          fsgdataPtrHost[2] = rho;

          ++counter[face];
        }
      }
    }

    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (!cellIndices[face].empty()) {
        const ConditionalKey key(
            *KernelNames::BoundaryConditions, *ComputationKind::FreeSurfaceGravity, face);
        checkKey(key);
        (*currentIndicesTable_)[key].set(inner_keys::Indices::Id::Cells, cellIndices[face]);

        (*currentTable_)[key].set(inner_keys::Wp::Id::Derivatives, derivatives[face]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::Dofs, dofsPtrs[face]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::NeighborIntegrationData, neighPtrs[face]);

        (*currentTable_)[key].set(inner_keys::Wp::Id::T, t[face]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::Tinv, tInv[face]);

        (*currentTable_)[key].set(inner_keys::Wp::Id::FaceDisplacement, displacementsPtrs[face]);

        (*currentTable_)[key].set(inner_keys::Wp::Id::NodalAvgDisplacements,
                                  nodalAvgDisplacementsPtrs[face]);

        (*currentTable_)[key].set(inner_keys::Wp::Id::FSGData, fsgdata[face]);
      }
    }
  }
}

void LocalIntegrationRecorder::recordDirichletBc() {
  const auto size = currentLayer_->size();
  if (size > 0) {
    std::array<std::vector<real*>, Cell::NumFaces> dofsPtrs{};
    std::array<std::vector<real*>, Cell::NumFaces> neighPtrs{};

    std::array<std::vector<real*>, Cell::NumFaces> dirichletOffsetPtrs{};

    std::array<std::size_t, 4> counter{};

    for (std::size_t cell = 0; cell < size; ++cell) {
      auto data = currentLayer_->cellRef(cell, AllocationPlace::Device);
      auto dataHost = currentLayer_->cellRef(cell, AllocationPlace::Host);

      for (std::size_t face = 0; face < 4; ++face) {
        if (dataHost.get<LTS::CellInformation>().faceTypes[face] == FaceType::Dirichlet) {

          dofsPtrs[face].push_back(static_cast<real*>(data.get<LTS::Dofs>()));
          neighPtrs[face].push_back(
              reinterpret_cast<real*>(&data.get<LTS::NeighboringIntegration>()));

          dirichletOffsetPtrs[face].push_back(
              dataHost.get<LTS::BoundaryMappingDevice>()[face].dirichletOffset);

          ++counter[face];
        }
      }
    }

    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (!dofsPtrs[face].empty()) {
        const ConditionalKey key(
            *KernelNames::BoundaryConditions, *ComputationKind::Dirichlet, face);
        checkKey(key);
        (*currentTable_)[key].set(inner_keys::Wp::Id::Dofs, dofsPtrs[face]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::NeighborIntegrationData, neighPtrs[face]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::DirichletOffset, dirichletOffsetPtrs[face]);
      }
    }
  }
}

void LocalIntegrationRecorder::recordAnalyticalBc(LTS::Layer& layer) {
  const auto size = currentLayer_->size();
  if (size > 0) {
    std::array<std::vector<real*>, Cell::NumFaces> dofsPtrs{};
    std::array<std::vector<real*>, Cell::NumFaces> neighPtrs{};
    std::array<std::vector<unsigned>, Cell::NumFaces> cellIndices{};
    std::array<std::vector<real*>, Cell::NumFaces> analytical{};

    real* analyticScratch =
        reinterpret_cast<real*>(layer.var<LTS::AnalyticScratch>(AllocationPlace::Device));

    for (std::size_t cell = 0; cell < size; ++cell) {
      auto data = currentLayer_->cellRef(cell, AllocationPlace::Device);
      auto dataHost = currentLayer_->cellRef(cell, AllocationPlace::Host);

      for (std::size_t face = 0; face < 4; ++face) {
        if (dataHost.get<LTS::CellInformation>().faceTypes[face] == FaceType::Analytical) {
          cellIndices[face].push_back(cell);
          dofsPtrs[face].push_back(data.get<LTS::Dofs>());
          neighPtrs[face].push_back(
              reinterpret_cast<real*>(&data.get<LTS::NeighboringIntegration>()));
          analytical[face].push_back(analyticScratch + cell * tensor::INodal::size());
        }
      }
    }

    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (!cellIndices[face].empty()) {
        const ConditionalKey key(
            *KernelNames::BoundaryConditions, *ComputationKind::Analytical, face);
        checkKey(key);
        (*currentIndicesTable_)[key].set(inner_keys::Indices::Id::Cells, cellIndices[face]);

        (*currentTable_)[key].set(inner_keys::Wp::Id::Dofs, dofsPtrs[face]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::NeighborIntegrationData, neighPtrs[face]);

        (*currentTable_)[key].set(inner_keys::Wp::Id::Analytical, analytical[face]);
      }
    }
  }
}

// NOLINTEND (-misc-const-correctness)
