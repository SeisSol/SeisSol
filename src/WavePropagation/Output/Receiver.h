// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_RECEIVER_H_
#define SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_RECEIVER_H_

#include "Core/Common/Executor.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/PointMapper.h"
#include "Core/Memory/DataCollector.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Transformation.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/Solver.h"

#include <Eigen/Dense>
#include <optional>
#include <unordered_map>
#include <vector>

namespace seissol {
class SeisSol;

namespace kernels {
struct Receiver {
  Receiver(std::size_t pointId,
           Eigen::Vector3d position,
           const seissol::geometry::CellTransform& transform,
           size_t reserved);
  std::size_t pointId;
  Eigen::Vector3d position;
  basisFunction::SampledBasisFunctions<real> basisFunctions;
  basisFunction::SampledBasisFunctionDerivatives<real> basisFunctionDerivatives;
  std::vector<real> output;
};

/**
  A cell carrying at least one receiver. The time evaluation runs once per cell, and only the
  point evaluation is repeated for each receiver in it.
 */
struct ReceiverCell {
  ReceiverCell(std::size_t meshId, LTS::Ref dataHost, LTS::Ref dataDevice);
  std::size_t meshId{};
  std::size_t ltsPosition{};
  LTS::Ref dataHost;
  LTS::Ref dataDevice;
  std::vector<std::size_t> receiverIds;
};

struct DerivedReceiverQuantity {
  virtual ~DerivedReceiverQuantity() = default;
  [[nodiscard]] virtual std::vector<std::string> quantities() const = 0;
  virtual void compute(size_t sim,
                       std::vector<real>&,
                       seissol::init::QAtPoint::view::type&,
                       seissol::init::QDerivativeAtPoint::view::type&) = 0;
};

struct ReceiverRotation : public DerivedReceiverQuantity {
  ~ReceiverRotation() override = default;
  [[nodiscard]] std::vector<std::string> quantities() const override;
  void compute(size_t sim,
               std::vector<real>& /*output*/,
               seissol::init::QAtPoint::view::type& /*qAtPoint*/,
               seissol::init::QDerivativeAtPoint::view::type& /*qDerivativeAtPoint*/) override;
};

struct ReceiverStrain : public DerivedReceiverQuantity {
  ~ReceiverStrain() override = default;
  [[nodiscard]] std::vector<std::string> quantities() const override;
  void compute(size_t sim,
               std::vector<real>& /*output*/,
               seissol::init::QAtPoint::view::type& /*qAtPoint*/,
               seissol::init::QDerivativeAtPoint::view::type& /*qDerivativeAtPoint*/) override;
};

class ReceiverCluster {
  public:
  explicit ReceiverCluster(seissol::SeisSol& seissolInstance);

  ReceiverCluster(const CompoundGlobalData& global,
                  const std::vector<std::size_t>& quantities,
                  double samplingInterval,
                  double syncPointInterval,
                  const std::vector<std::shared_ptr<DerivedReceiverQuantity>>& derivedQuantities,
                  seissol::SeisSol& seissolInstance);

  void addReceiver(std::size_t meshId,
                   std::size_t pointId,
                   const Eigen::Vector3d& point,
                   const seissol::geometry::MeshReader& mesh,
                   const LTS::Backmap& backmap);

  //! Returns new receiver time
  double calcReceivers(double time,
                       double expansionPoint,
                       double timeStepWidth,
                       Executor executor,
                       parallel::runtime::StreamRuntime& runtime);

  std::vector<Receiver>::iterator begin() { return receivers_.begin(); }

  std::vector<Receiver>::iterator end() { return receivers_.end(); }

  [[nodiscard]] size_t ncols() const;

  void allocateData();
  void freeData();

  //! @brief Waits for the samples taken so far to be in the output of the receivers.
  void waitForSamples();

  private:
  std::optional<parallel::runtime::StreamRuntime> extraRuntime_;
  std::unique_ptr<seissol::parallel::DataCollector<real>> deviceCollector_{nullptr};
  // anelastic DOFs (LinearCKAnelastic only); their host copy is stale between sync points or,
  // with USM, written by the device concurrently
  std::unique_ptr<seissol::parallel::DataCollector<real>> deviceCollectorAne_{nullptr};
  std::vector<Receiver> receivers_;
  std::vector<ReceiverCell> receiverCells_;
  std::unordered_map<std::size_t, std::size_t> meshToReceiverCell_;
  seissol::kernels::Spacetime spacetimeKernel_;
  seissol::kernels::Time timeKernel_;
  std::vector<std::size_t> quantities_;
  PerformanceEstimate estimatePerCell_{};
  PerformanceEstimate estimatePerCellStep_{};
  PerformanceEstimate estimatePerPoint_{};
  std::size_t perfHandle_{};
  double samplingInterval_;
  double syncPointInterval_;
  std::vector<std::shared_ptr<DerivedReceiverQuantity>> derivedQuantities_;
  seissol::SeisSol& seissolInstance_;
};
} // namespace kernels
} // namespace seissol

#endif // SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_RECEIVER_H_
