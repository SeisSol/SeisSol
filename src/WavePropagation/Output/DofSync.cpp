// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DofSync.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Layout/Halo.h"
#include "WavePropagation/Solver/Storage.h"

#include <cstdint>
#include <mpi.h>
#include <utils/logger.h>
#include <vector>

namespace seissol::writer {

void DofSync::setup(const initializer::MeshLayout& layout, LTS::Storage* storage) {
  exchanges_.clear();
  hostData_ = {};
  add<LTS::Dofs, LTS::DofsHalo>(layout, *storage);
}

void DofSync::run(const Exchange& exchange) {
  // TODO: unify with the haloCommunication functions

  std::vector<MPI_Request> requests;
  for (auto& layer : exchange.storage->leaves(Interior)) {
    const auto varIndex =
        layer.getIdentifier().halo == HaloType::Ghost ? exchange.onGhost : exchange.onCopy;
    auto* data = reinterpret_cast<uint8_t*>(layer.varUntyped(varIndex));
    const auto elemsize = exchange.storage->info(varIndex).bytesLayer(layer.getIdentifier());

    if (layer.getIdentifier().halo == HaloType::Ghost) {
      for (const auto& remote : exchange.layout[layer.id()].regions) {
        auto& request = requests.emplace_back(MPI_REQUEST_NULL);
        MPI_Irecv(data,
                  remote.count * elemsize,
                  MPI_BYTE,
                  remote.rank,
                  remote.tag,
                  seissol::Mpi::mpi.comm(),
                  &request);
        data += elemsize * remote.count;
      }
    } else if (layer.getIdentifier().halo == HaloType::Copy) {
      for (const auto& remote : exchange.layout[layer.id()].regions) {
        auto& request = requests.emplace_back(MPI_REQUEST_NULL);
        MPI_Isend(data,
                  remote.count * elemsize,
                  MPI_BYTE,
                  remote.rank,
                  remote.tag,
                  seissol::Mpi::mpi.comm(),
                  &request);
        data += elemsize * remote.count;
      }
    }
  }

  MPI_Waitall(requests.size(), requests.data(), MPI_STATUSES_IGNORE);
}

void DofSync::syncDofs(double time) {
  if (time_ == time) {
    return;
  }

  time_ = time;

  logInfo() << "Synchronizing halo dofs for output.";

  seissol::Mpi::mpi.barrier();

  // (one after the other, as they share the tags of their messages)
  for (const auto& exchange : exchanges_) {
    run(exchange);
  }

  logInfo() << "Synchronizing halo dofs for output. Done.";
}

} // namespace seissol::writer
