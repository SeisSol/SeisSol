// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_CONVERGENCEREPORT_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_CONVERGENCEREPORT_H_

#include "Core/Common/Json.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/HostData.h"
#include "Core/Modules/Module.h"
#include "Core/Modules/Modules.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <cstdint>

namespace seissol::dr::output {

/**
 * Says in the log how often the solve of a rate-and-state law has stopped at its limits without
 * converging, and where: at the synchronization points of the run, to which it adds none, each time
 * the count has at least doubled, and at the end of the run. The law counts the sub-steps for every
 * point of the faults (see LTSRateAndState::UnconvergedSlipRates).
 */
class ConvergenceReport : public Module {
  public:
  /// For the faces `faces` of the faults of `mesh`, with the limits of `parameters`; registers with
  /// `modules`.
  ConvergenceReport(Modules& modules,
                    const seissol::initializer::parameters::DRParameters& parameters,
                    const geometry::MeshReader& mesh,
                    DynamicRupture::Storage& faces);

  [[nodiscard]] seissol::initializer::HostData hostData() const override;

  [[nodiscard]] bool processesAsynchronously() const override { return true; }

  void processSyncPoint(double time) override;

  void simulationEnd() override;

  /// The counts so far, for the summary of the run.
  [[nodiscard]] const json::Value& summary() const { return summary_; }

  private:
  /// Counts over all ranks, and reports if there are at least `least` failures. Collective.
  void report(std::uint64_t least);

  const seissol::initializer::parameters::DRParameters* parameters_;
  const geometry::MeshReader* mesh_;
  DynamicRupture::Storage* faces_;
  /// the time of the last synchronization point
  double time_{0};
  /// how many failures the last report had
  std::uint64_t reported_{0};
  json::Value summary_;
};

} // namespace seissol::dr::output

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_CONVERGENCEREPORT_H_
