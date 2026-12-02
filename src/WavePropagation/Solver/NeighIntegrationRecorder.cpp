// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Kernels/BatchRecorders/Recorders.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Tree/Layer.h"
#include "GeneratedCode/tensor.h"
#include "Kernels/Precision.h"
#include "WavePropagation/Solver/Solver.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <utils/logger.h>
#include <vector>
#include <yateto.h>

// NOLINTBEGIN (-misc-const-correctness)

namespace seissol::tensor {
struct Qext;
}

using namespace seissol::initializer;

namespace seissol::recording {

namespace {
/// The face kinds without a neighbour that a ghost rule can be folded into,
/// in the order the tables below index them by.
constexpr std::array<FaceType, 2> BoundaryFaceKinds{FaceType::FreeSurface, FaceType::Outflow};

constexpr std::array<FaceKinds, 2> BoundaryFaceKeys{FaceKinds::FreeSurface, FaceKinds::Outflow};

std::size_t boundaryKindIndex(FaceType faceType) {
  for (std::size_t i = 0; i < BoundaryFaceKinds.size(); ++i) {
    if (BoundaryFaceKinds[i] == faceType) {
      return i;
    }
  }
  logError() << "Not a boundary face kind with a ghost rule:" << static_cast<int>(faceType);
  return 0;
}
} // namespace

void NeighIntegrationRecorder::record(LTS::Layer& layer) {
  setUpContext(layer);
  idofsAddressRegistry_.clear();

  recordDofsTimeEvaluation();
  recordNeighborFluxIntegrals();
}

void NeighIntegrationRecorder::recordDofsTimeEvaluation() {
  auto* faceNeighborsDevice = currentLayer_->var<LTS::FaceNeighborsDevice>();
  real* integratedDofsScratch =
      static_cast<real*>(currentLayer_->var<LTS::IntegratedDofsScratch>(AllocationPlace::Device));

  const auto size = currentLayer_->size();
  if (size > 0) {
    std::vector<real*> ltsIDofsPtrs{};
    std::vector<real*> ltsDerivativesPtrs{};
    std::vector<real*> gtsDerivativesPtrs{};
    std::vector<real*> gtsIDofsPtrs{};

    for (std::size_t cell = 0; cell < size; ++cell) {
      auto dataHost = currentLayer_->cellRef(cell, AllocationPlace::Host);

      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        real* neighborBuffer = faceNeighborsDevice[cell][face];

        // check whether a neighbor element idofs has not been counted twice
        if ((idofsAddressRegistry_.find(neighborBuffer) == idofsAddressRegistry_.end())) {

          // maybe, because of BCs, a pointer can be a nullptr, i.e. skip it
          if (neighborBuffer != nullptr) {
            if (dataHost.get<LTS::CellInformation>().faceTypes[face] == FaceType::Regular) {

              const bool isNeighbProvidesDerivatives =
                  dataHost.get<LTS::CellInformation>().ltsSetup.neighborBuffer(face) ==
                  BufferType::Derivatives;

              if (isNeighbProvidesDerivatives) {
                real* nextTempIDofsPtr = &integratedDofsScratch[integratedDofsAddressCounter_];

                const bool isGtsNeighbor =
                    dataHost.get<LTS::CellInformation>().ltsSetup.neighborGTSRelation(face);
                if (isGtsNeighbor) {

                  // might effectively not occur anymore; but we keep it anyways (for now)
                  // (formerly, this was due to AccumulatedIntegrals and StepIntegrals not being
                  // allowed to coexist; so we used Derivatives instead)

                  idofsAddressRegistry_[neighborBuffer] = nextTempIDofsPtr;
                  gtsIDofsPtrs.push_back(nextTempIDofsPtr);
                  gtsDerivativesPtrs.push_back(neighborBuffer);

                } else {
                  idofsAddressRegistry_[neighborBuffer] = nextTempIDofsPtr;
                  ltsIDofsPtrs.push_back(nextTempIDofsPtr);
                  ltsDerivativesPtrs.push_back(neighborBuffer);
                }
                integratedDofsAddressCounter_ += kernels::Solver::IntegralsSize;
              } else {
                idofsAddressRegistry_[neighborBuffer] = neighborBuffer;
              }
            }
          }
        }
      }
    }

    if (!gtsIDofsPtrs.empty()) {
      const ConditionalKey key(*KernelNames::NeighborFlux, *ComputationKind::WithGtsDerivatives);
      checkKey(key);
      (*currentTable_)[key].set(inner_keys::Wp::Id::Derivatives, gtsDerivativesPtrs);
      (*currentTable_)[key].set(inner_keys::Wp::Id::Idofs, gtsIDofsPtrs);
    }

    if (!ltsIDofsPtrs.empty()) {
      const ConditionalKey key(*KernelNames::NeighborFlux, *ComputationKind::WithLtsDerivatives);
      checkKey(key);
      (*currentTable_)[key].set(inner_keys::Wp::Id::Derivatives, ltsDerivativesPtrs);
      (*currentTable_)[key].set(inner_keys::Wp::Id::Idofs, ltsIDofsPtrs);
    }
  }
}

void NeighIntegrationRecorder::recordNeighborFluxIntegrals() {
  auto* faceNeighborsDevice = currentLayer_->var<LTS::FaceNeighborsDevice>();

  std::array<std::vector<real*>[*FaceRelations::Count], *FaceId::Count> regularPeriodicDofs {};
  std::array<std::vector<real*>[*FaceRelations::Count], *FaceId::Count> regularPeriodicIDofs {};
  std::array<std::vector<real*>[*FaceRelations::Count], *FaceId::Count> regularPeriodicAminusT {};
  // The cell's own integrals. A linear flux never read them here; one that is
  // scaled with the larger of the two sides' wave speeds does, because one of
  // the two sides is this cell.
  std::array<std::vector<real*>[*FaceRelations::Count], *FaceId::Count> regularPeriodicIntegrals {};
  // Both halves of a face are formed here, so both matrices of its pair are
  // read: the constant half sits with the cell's own integration data.
  std::array<std::vector<real*>[*FaceRelations::Count], *FaceId::Count> regularPeriodicAplusT {};

  std::array<std::vector<real*>[*DrFaceRelations::Count], *FaceId::Count> drDofs {};
  std::array<std::vector<real*>[*DrFaceRelations::Count], *FaceId::Count> drGodunov {};
  std::array<std::vector<real*>[*DrFaceRelations::Count], *FaceId::Count> drFluxSolver {};

  // A face without a neighbour. It has only the half the cell applies itself,
  // and no face relation to apply it under -- the ghost rule is folded into
  // its pair of matrices, so the kind of the face is all that is left of it.
  std::array<std::array<std::vector<real*>, *FaceId::Count>, BoundaryFaceKinds.size()>
      boundaryDofs{};
  std::array<std::array<std::vector<real*>, *FaceId::Count>, BoundaryFaceKinds.size()>
      boundaryIntegrals{};
  std::array<std::array<std::vector<real*>, *FaceId::Count>, BoundaryFaceKinds.size()>
      boundaryAplusT{};
  std::array<std::array<std::vector<real*>, *FaceId::Count>, BoundaryFaceKinds.size()>
      boundaryAminusT{};

  std::array<std::vector<real*>[*FaceRelations::Count], *FaceId::Count> regularDofsExt {};
  std::array<std::vector<real*>[*DrFaceRelations::Count], *FaceId::Count> drDofsExt {};

  const auto* drMappingDevice = currentLayer_->var<LTS::DRMappingDevice>();

  // The cell's own integrals, which is the buffer its predictor wrote --
  // not the copy of the state the integrated-quantities output keeps, which
  // is as wide as the state and is not allocated unless that output is on.
  real* const* stepIntegrals = currentLayer_->var<LTS::StepIntegralsDevice>();

  auto* dofsExt = currentLayer_->var<LTS::DofsExtScratch>(AllocationPlace::Device);

  const auto size = currentLayer_->size();
  for (std::size_t cell = 0; cell < size; ++cell) {
    auto data = currentLayer_->cellRef(cell, AllocationPlace::Device);
    auto dataHost = currentLayer_->cellRef(cell, AllocationPlace::Host);

    for (std::size_t face = 0; face < Cell::NumFaces; face++) {
      switch (dataHost.get<LTS::CellInformation>().faceTypes[face]) {
      case FaceType::Regular: {
        // compute face type relation

        real* neighborBufferPtr = faceNeighborsDevice[cell][face];
        // maybe, because of BCs, a pointer can be a nullptr, i.e. skip it
        if (neighborBufferPtr != nullptr) {
          const auto faceRelation =
              dataHost.get<LTS::CellInformation>().faceRelations[face][0] + 4 * face;

          assert((*FaceRelations::Count) > faceRelation &&
                 "incorrect face relation count has been detected");

          regularPeriodicDofs[face][faceRelation].push_back(
              static_cast<real*>(data.get<LTS::Dofs>()));
          regularPeriodicIDofs[face][faceRelation].push_back(
              idofsAddressRegistry_[neighborBufferPtr]);
          if constexpr (Config::Solver == SolverType::NonLinearCK) {
            regularPeriodicIntegrals[face][faceRelation].push_back(stepIntegrals[cell]);
            regularPeriodicAplusT[face][faceRelation].push_back(
                reinterpret_cast<real*>(&data.get<LTS::LocalIntegration>()));
          }
          regularPeriodicAminusT[face][faceRelation].push_back(
              reinterpret_cast<real*>(&data.get<LTS::NeighboringIntegration>()));
          if constexpr (Config::Solver == SolverType::LinearCKAnelastic) {
            regularDofsExt[face][faceRelation].push_back(static_cast<real*>(dofsExt) +
                                                         kernels::size<tensor::Qext>() * cell);
          }
        }
        break;
      }
      case FaceType::DynamicRupture: {
        const std::size_t faceRelation =
            drMappingDevice[cell][face].side + 4 * drMappingDevice[cell][face].faceRelation;
        assert((*DrFaceRelations::Count) > faceRelation &&
               "incorrect face relation count in dyn. rupture has been detected");
        assert(drMappingDevice[cell][face].side == face &&
               "the batched neighbor integral only visits the side of the face itself");
        drDofs[face][faceRelation].push_back(static_cast<real*>(data.get<LTS::Dofs>()));
        drGodunov[face][faceRelation].push_back(drMappingDevice[cell][face].godunov);
        drFluxSolver[face][faceRelation].push_back(drMappingDevice[cell][face].fluxSolver);
        if constexpr (Config::Solver == SolverType::LinearCKAnelastic) {
          drDofsExt[face][faceRelation].push_back(static_cast<real*>(dofsExt) +
                                                  kernels::size<tensor::Qext>() * cell);
        }
        break;
      }
      case FaceType::FreeSurface:
        [[fallthrough]];
      case FaceType::Outflow: {
        // Do not need to compute anything in the neighboring macro-kernel
        // for most boundary conditions
        if constexpr (Config::Solver == SolverType::NonLinearCK) {
          // Except here: such a face has a half of its own, applied with the
          // pair its ghost rule was folded into, and there is no far state --
          // its own stands in. It is recorded under the kind of the face
          // rather than with the regular ones, because the key of a regular
          // face carries a face relation and runs both halves.
          const auto kind = boundaryKindIndex(dataHost.get<LTS::CellInformation>().faceTypes[face]);
          boundaryDofs[kind][face].push_back(static_cast<real*>(data.get<LTS::Dofs>()));
          boundaryIntegrals[kind][face].push_back(stepIntegrals[cell]);
          boundaryAplusT[kind][face].push_back(
              reinterpret_cast<real*>(&data.get<LTS::LocalIntegration>()));
          boundaryAminusT[kind][face].push_back(
              reinterpret_cast<real*>(&data.get<LTS::NeighboringIntegration>()));
        }
        break;
      }
      case FaceType::Analytical:
        [[fallthrough]];
      case FaceType::FreeSurfaceGravity:
        [[fallthrough]];
      case FaceType::Dirichlet: {
        // Do not need to compute anything in the neighboring macro-kernel
        // for most boundary conditions
        if constexpr (Config::Solver == SolverType::NonLinearCK) {
          // These three have no ghost rule in this solver; the setup of the
          // cell-local matrices says so first, and this is the same refusal.
          logError() << "The nonlinear solver has no ghost rule for face type"
                     << static_cast<int>(dataHost.get<LTS::CellInformation>().faceTypes[face])
                     << "yet.";
        }
        break;
      }
      default: {
        logError() << "unknown boundary condition type: "
                   << static_cast<int>(dataHost.get<LTS::CellInformation>().faceTypes[face]);
      }
      }
    }
  }

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    // regular and periodic
    for (size_t faceRelation = 0; faceRelation < (*FaceRelations::Count); ++faceRelation) {
      if (!regularPeriodicDofs[face][faceRelation].empty()) {
        const ConditionalKey key(
            *KernelNames::NeighborFlux, *FaceKinds::Regular, face, faceRelation);
        checkKey(key);

        (*currentTable_)[key].set(inner_keys::Wp::Id::Idofs,
                                  regularPeriodicIDofs[face][faceRelation]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::Dofs,
                                  regularPeriodicDofs[face][faceRelation]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::NeighborIntegrationData,
                                  regularPeriodicAminusT[face][faceRelation]);
        if constexpr (Config::Solver == SolverType::NonLinearCK) {
          (*currentTable_)[key].set(inner_keys::Wp::Id::Integrals,
                                    regularPeriodicIntegrals[face][faceRelation]);
          (*currentTable_)[key].set(inner_keys::Wp::Id::LocalIntegrationData,
                                    regularPeriodicAplusT[face][faceRelation]);
        }
        if constexpr (Config::Solver == SolverType::LinearCKAnelastic) {
          (*currentTable_)[key].set(inner_keys::Wp::Id::DofsExt,
                                    regularDofsExt[face][faceRelation]);
        }
      }
    }

    // faces without a neighbour, one key per kind: only the cell's own half
    // of the flux runs for them, so they carry no face relation
    if constexpr (Config::Solver == SolverType::NonLinearCK) {
      for (std::size_t kind = 0; kind < BoundaryFaceKinds.size(); ++kind) {
        if (boundaryDofs[kind][face].empty()) {
          continue;
        }
        const ConditionalKey key(
            *KernelNames::NeighborFlux, *BoundaryFaceKeys[kind], face, *FaceRelations::Any);
        checkKey(key);

        (*currentTable_)[key].set(inner_keys::Wp::Id::Dofs, boundaryDofs[kind][face]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::Integrals, boundaryIntegrals[kind][face]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::Idofs, boundaryIntegrals[kind][face]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::LocalIntegrationData,
                                  boundaryAplusT[kind][face]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::NeighborIntegrationData,
                                  boundaryAminusT[kind][face]);
      }
    }

    // dynamic rupture
    for (std::size_t faceRelation = 0; faceRelation < (*DrFaceRelations::Count); ++faceRelation) {
      if (!drDofs[face][faceRelation].empty()) {
        const ConditionalKey key(
            *KernelNames::NeighborFlux, *FaceKinds::DynamicRupture, face, faceRelation);
        checkKey(key);

        (*currentTable_)[key].set(inner_keys::Wp::Id::Dofs, drDofs[face][faceRelation]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::Godunov, drGodunov[face][faceRelation]);
        (*currentTable_)[key].set(inner_keys::Wp::Id::FluxSolver, drFluxSolver[face][faceRelation]);
        if constexpr (Config::Solver == SolverType::LinearCKAnelastic) {
          (*currentTable_)[key].set(inner_keys::Wp::Id::DofsExt, drDofsExt[face][faceRelation]);
        }
      }
    }
  }
}

} // namespace seissol::recording

// NOLINTEND (-misc-const-correctness)
