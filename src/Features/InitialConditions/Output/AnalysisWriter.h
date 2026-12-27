// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_INITIALCONDITIONS_OUTPUT_ANALYSISWRITER_H_
#define SEISSOL_SRC_FEATURES_INITIALCONDITIONS_OUTPUT_ANALYSISWRITER_H_

#include "Core/Common/ConfigRegistry.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/HostData.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Quadrature.h"
#include "Core/Numerical/Transformation.h"
#include "Core/Parallel/MPI.h"
#include "Core/Run/Context.h"
#include "Features/InitialConditions/InitializationParameters.h"
#include "WavePropagation/Physics/InitialField.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace seissol::writer {
/**
 * Compares the solution at the end of a run with the initial condition at that time, where this is
 * an analytical solution: it writes the errors in the L1, L2 and maximum norm, absolute and
 * relative, to the log and to the file `<prefix>-analysis.csv` (one for each configuration, if the
 * run has several).
 */
class AnalysisWriter {
  private:
  RunContext& run_;

  bool isEnabled_{false}; // TODO(Lukas) Do we need this?
  const seissol::geometry::MeshReader* meshReader_{};

  std::string fileNamePrefix_;

  // what init() gives: the initial conditions, as set up and per configuration, and the cells
  initializer::parameters::InitializationParameters initialization_;
  const std::vector<std::vector<std::unique_ptr<physics::InitialField>>>* initialConditions_{
      nullptr};
  LTS::Storage* storage_{nullptr};
  std::size_t simulationCount_{1};

  /// Compares the cells of the configurations `group` with the initial condition, which hold their
  /// degrees of freedom as the first of them, `Cfg`, does (a configuration and its companions);
  /// `configLabel` tells the configuration apart in the log, `fileName` is the table the errors go
  /// to.
  template <typename Cfg>
  void printAnalysisOf(double simulationTime,
                       const std::vector<ConfigId>& group,
                       const std::string& configLabel,
                       const std::string& fileName);

  public:
  explicit AnalysisWriter(RunContext& run) : run_(run) {}

  /// The cells of `storage` are compared with their `initialConditions` (by configuration), for
  /// `simulationCount` simulations. The mesh, the initial conditions and the storage have to live
  /// until printAnalysis().
  void init(
      const seissol::geometry::MeshReader* meshReader,
      std::string_view fileNamePrefix,
      const initializer::parameters::InitializationParameters& initialization,
      const std::vector<std::vector<std::unique_ptr<physics::InitialField>>>& initialConditions,
      LTS::Storage& storage,
      std::size_t simulationCount) {
    isEnabled_ = true;
    this->meshReader_ = meshReader;
    fileNamePrefix_ = std::string(fileNamePrefix);
    initialization_ = initialization;
    initialConditions_ = &initialConditions;
    storage_ = &storage;
    simulationCount_ = simulationCount;
  }

  /// Compares the cells with the initial condition at the time `simulationTime`, if analyses().
  /// Collective; the variables of hostData() have to be up to date on the host.
  void printAnalysis(double simulationTime);

  /// Whether printAnalysis() compares the cells with the initial condition: once it is set up
  /// (init()), for an initial condition that is a solution (not zero, travelling or a pressure
  /// injection).
  [[nodiscard]] bool analyses() const;

  /// The variables printAnalysis() reads on the host, which get copied there from the device at the
  /// end of the simulation (as the modules say theirs, cf. Module::hostData()): the unknowns of the
  /// cells, if it analyses; their material and mesh data live on the host only.
  [[nodiscard]] initializer::HostData hostData() const;
}; // class AnalysisWriter

} // namespace seissol::writer

#endif // SEISSOL_SRC_FEATURES_INITIALCONDITIONS_OUTPUT_ANALYSISWRITER_H_
