// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_READER_DISTRIBUTION_H_
#define SEISSOL_SRC_CORE_IO_READER_DISTRIBUTION_H_

#include "Core/IO/Datatype/Inference.h"
#include "Core/IO/Datatype/MPIType.h"

#include <cstddef>
#include <functional>
#include <mpi.h>
#include <vector>

namespace seissol::io::reader {

class Distributor {
  public:
  class DistributionInstance {
public:
    explicit DistributionInstance(const std::function<void()>& completion);
    void complete();

private:
    bool completed_{false};
    std::function<void()> completion_;
  };

  explicit Distributor(MPI_Comm comm);

  ~Distributor();

  Distributor(const Distributor&);
  auto operator=(const Distributor&) -> Distributor&;

  // a DistributionInstance points to its distributor until it is complete, so none may move
  Distributor(Distributor&&) = delete;
  auto operator=(Distributor&&) -> Distributor& = delete;

  void setup(const std::vector<std::size_t>& sourceIds, const std::vector<std::size_t>& targetIds);

  template <typename T>
  DistributionInstance distribute(T* target,
                                  const T* source,
                                  MPI_Datatype datatype = seissol::io::datatype::convertToMPI(
                                      seissol::io::datatype::inferDatatype<T>())) {
    return distributeRaw(target,
                         source,
                         datatype,
                         datatype,
                         std::optional<std::function<void(void*, const void*)>>());
  }

  template <typename S, typename T>
  DistributionInstance
      distributeTransform(S* target,
                          const T* source,
                          const std::function<void(void*, const void*)>& transform,
                          MPI_Datatype datatype = seissol::io::datatype::convertToMPI(
                              seissol::io::datatype::inferDatatype<T>()),
                          MPI_Datatype datatypeTarget = seissol::io::datatype::convertToMPI(
                              seissol::io::datatype::inferDatatype<S>())) {
    return distributeRaw(target, source, datatype, datatypeTarget, transform);
  }

  // distributes data. Note that in-place operations are supported.
  DistributionInstance
      distributeRaw(void* target,
                    const void* source,
                    MPI_Datatype datatype,
                    MPI_Datatype datatypeTarget,
                    const std::optional<std::function<void(void*, const void*)>>& transform);

  private:
  std::vector<std::size_t> sendOffsets_;
  std::vector<std::size_t> recvOffsets_;
  std::vector<std::size_t> sendReorder_;
  std::vector<std::size_t> recvReorder_;
  MPI_Comm comm_;
};
} // namespace seissol::io::reader

#endif // SEISSOL_SRC_CORE_IO_READER_DISTRIBUTION_H_
