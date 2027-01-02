// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "FacePlace.h"

#include "Core/Common/Constants.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Parallel/MPI.h"

#include <cstddef>
#include <cstdint>
#include <mpi.h>
#include <sstream>
#include <string>
#include <vector>

namespace seissol::dr::output {

std::string facePlace(const geometry::MeshReader& mesh, std::size_t meshFace, bool here) {
  const auto owner = Mpi::mpi.allreduce(here ? Mpi::mpi.rank() : Mpi::mpi.size(), MPI_MIN);
  std::vector<double> center(Cell::Dim);
  std::vector<std::int64_t> place(3);
  if (Mpi::mpi.rank() == owner) {
    const auto& face = mesh.getFault()[meshFace];
    CoordinateT point{};
    MeshTools::center(
        mesh.getElements()[face.element.value()], face.side, mesh.getVertices(), point);
    center.assign(point.begin(), point.end());
    place = {face.side, static_cast<std::int64_t>(face.globalId), face.tag};
  }
  Mpi::mpi.broadcastContainer(center, owner);
  Mpi::mpi.broadcastContainer(place, owner);

  std::ostringstream text;
  text << "around [" << center[0] << ", " << center[1] << ", " << center[2] << "] in m (side "
       << place[0] << " of the cell " << place[1] << " of the mesh, with the fault tag " << place[2]
       << ")";
  return text.str();
}

} // namespace seissol::dr::output
