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

/// Sends values that have an ID each from the ranks that have them to those that need them, such as
/// the data of a checkpoint to the cells of a run. setup() settles who sends what to whom; then
/// each call of distribute() sends one variable.
class Distributor {
  public:
  /// Values on their way. They are in the target after complete(), which has to be called (once
  /// more does nothing); until then, the target and the distributor have to stay in place.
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

  /// Settles which rank sends what, given the IDs of the values this rank has, and of those it
  /// needs. Collective. An ID that no rank has ends the program.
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

  /// Starts to send the values at `source`, one per source ID, to `target`, one per target ID. The
  /// source is copied before the call returns, so it may be the target as well.
  /// `transform(target, source)` converts a value in complete(), on several threads at once;
  /// without it, both types have to be the same. All ranks have to start the same variables in the
  /// same order.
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
