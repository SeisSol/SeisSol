// SPDX-FileCopyrightText: 2023 SeisSol Group
// SPDX-FileCopyrightText: 2023 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_SOURCETERM_SOLVER_POINTSOURCECLUSTERONDEVICE_H_
#define SEISSOL_SRC_FEATURES_SOURCETERM_SOLVER_POINTSOURCECLUSTERONDEVICE_H_

#include "Features/SourceTerm/Typedefs.h"
#include "PointSourceCluster.h"

#include <array>
#include <memory>

namespace seissol::kernels {
/// The point sources of a time cluster whose cells compute in the configuration `Cfg`, on the
/// device.
template <typename Cfg>
class PointSourceClusterOnDevice : public PointSourceCluster {
  public:
  PointSourceClusterOnDevice(std::shared_ptr<sourceterm::ClusterMapping> mapping,
                             std::shared_ptr<sourceterm::PointSources<Cfg>> sources);
  void addTimeIntegratedPointSources(double from,
                                     double timeStepSize,
                                     seissol::parallel::runtime::StreamRuntime& runtime) override;
  void setClock(const double* deviceClock) override;
  [[nodiscard]] std::size_t size() const override;

  private:
  std::shared_ptr<sourceterm::ClusterMapping> clusterMapping_;
  std::shared_ptr<sourceterm::PointSources<Cfg>> sources_;
  const double* clock_{nullptr};
};
} // namespace seissol::kernels

#endif // SEISSOL_SRC_FEATURES_SOURCETERM_SOLVER_POINTSOURCECLUSTERONDEVICE_H_
