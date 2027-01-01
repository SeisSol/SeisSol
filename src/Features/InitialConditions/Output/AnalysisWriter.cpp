// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "AnalysisWriter.h"

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/PreProcessorMacros.h"
#include "Core/Common/RunId.h"
#include "Core/Data/SimulationFiles.h"
#include "Core/Geometry/CellGeometry.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/IO/Instance/Point/Csv.h"
#include "Core/IO/WrittenFiles.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/HostData.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/ExactSum.h"
#include "Core/Numerical/Quadrature.h"
#include "Core/Parallel/MPI.h"
#include "Core/Parallel/OpenMP.h"
#include "Features/InitialConditions/EasiFields.h"
#include "Features/InitialConditions/InitializationParameters.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/InitialField.h" // IWYU pragma: keep
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <mpi.h>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::writer {

namespace {

/// `error` relative to the norm `reference` of the exact solution. Where that is zero, the result
/// is that of the division, but without one: it would stop a run with
/// SEISSOL_FLOATING_POINT_EXCEPTION=1.
double relativeTo(double reference, double error) {
  if (reference != 0) {
    return error / reference;
  }
  return error > 0 ? std::numeric_limits<double>::infinity()
                   : std::numeric_limits<double>::quiet_NaN();
}

} // namespace

bool AnalysisWriter::analyses() const {
  const auto initialConditionType = initialization_.type;
  return isEnabled_ &&
         initialConditionType != seissol::initializer::parameters::InitializationType::Zero &&
         initialConditionType != seissol::initializer::parameters::InitializationType::Travelling &&
         initialConditionType !=
             seissol::initializer::parameters::InitializationType::PressureInjection;
}

initializer::HostData AnalysisWriter::hostData() const {
  initializer::HostData data;
  if (analyses()) {
    data.add<LTS::Dofs>(*storage_);
  }
  return data;
}

void AnalysisWriter::printAnalysis(double simulationTime) {
  if (!analyses()) {
    return;
  }

  const auto initialConditionType = initialization_.type;
  logInfo() << "Print analysis for initial conditions" << static_cast<int>(initialConditionType)
            << " at time " << simulationTime;

  // every configuration of the run is compared on its own cells, in its quantities, together with
  // the cells of its companions (see OperatorVariant), which hold their degrees of freedom alike
  const auto groups = groupedByBase(storage_->configs());
  for (const auto& group : groups) {
    dispatchConfig(group.front(), [&](auto cfg) {
      using Cfg = decltype(cfg);
      if (groups.size() == 1) {
        printAnalysisOf<Cfg>(simulationTime, group, "", fileNamePrefix_ + "-analysis.csv");
      } else {
        const auto name = configName(configValue(group.front()));
        printAnalysisOf<Cfg>(simulationTime,
                             group,
                             " (configuration " + name + ")",
                             fileNamePrefix_ + "-analysis-" + name + ".csv");
      }
    });
  }
}

template <typename Cfg>
void AnalysisWriter::printAnalysisOf(double simulationTime,
                                     const std::vector<ConfigId>& group,
                                     const std::string& configLabel,
                                     const std::string& fileName) {
  const auto& mpi = seissol::Mpi::mpi;
  const auto initialConditionType = initialization_.type;

  // the cells of the configurations of the group, which they read as the first one of it does
  std::vector<const LTS::Layer*> layers;
  for (const auto& layer : storage_->leaves(Ghost)) {
    const auto config = layer.getIdentifier().config;
    if (std::ranges::find(group, config) != group.end()) {
      dispatchConfig(config, [&](auto layerCfg) {
        if (tensor::Q<decltype(layerCfg)>::size() != tensor::Q<Cfg>::size()) {
          logError() << "The configurations" << configName(configValue(config)).c_str() << "and"
                     << configName(configValue(configIdOf<Cfg>())).c_str()
                     << "hold the degrees of freedom of a cell differently.";
        }
      });
      layers.push_back(&layer);
    }
  }

  const auto& iniFields = initialConditions_->at(configIdOf<Cfg>());

  constexpr auto Variant = configIdOf<Cfg>();

  const std::vector<Vertex>& vertices = meshReader_->getVertices();
  const std::vector<Element>& elements = meshReader_->getElements();

  constexpr auto NumQuantities =
      tensor::Q<Cfg>::Shape[sizeof(tensor::Q<Cfg>::Shape) / sizeof(tensor::Q<Cfg>::Shape[0]) - 1];

  // Initialize quadrature nodes and weights.
  // TODO(Lukas) Increase quadrature order later.
  constexpr auto QuadPolyDegree = Cfg::ConvergenceOrder + 1;
  constexpr auto NumQuadPoints = QuadPolyDegree * QuadPolyDegree * QuadPolyDegree;

  // The quantities that the exact solution states, for which the errors are given: all quantities
  // of the solver, or from easi, which takes them by name, those of the medium. The memory
  // variables, which a solver may have behind them, have no names.
  constexpr std::size_t NamedQuantities = seissol::model::MaterialOf<Cfg>::Quantities.size();
  static_assert(NamedQuantities <= NumQuantities);
  const std::size_t quantityCount =
      initialConditionType == seissol::initializer::parameters::InitializationType::Easi
          ? NamedQuantities
          : NumQuantities;

  // the easi solution of every simulation, from each of their files once
  const initializer::parameters::SimulationFiles easiFields(initialization_.filenames);
  std::vector<double> data;

  if (initialConditionType == seissol::initializer::parameters::InitializationType::Easi) {
    data = initializer::projectEasiFields<Cfg>(
        easiFields.files, simulationTime, *meshReader_, initialization_.hasTime, run_.easi());
  }

  const auto rule = seissol::quadrature::simplexRule<3>(QuadPolyDegree);
  const auto& quadraturePoints = rule.first;
  const auto& quadratureWeights = rule.second;

  // the errors of all simulations, gathered on rank 0 as they are printed; "LInf_rel" is the
  // longest norm name
  seissol::io::instance::point::Csv table("analysis");
  table.addColumn<std::int32_t>("variable");
  table.addColumn<std::uint64_t>("simulation_index");
  table.addTextColumn("norm", 8);
  table.addColumn<double>("error");
  table.addTextColumn("runId", RunIdLength);
  const auto addObservation = [&table, &runId = run_.runId()](std::size_t variable,
                                                              std::size_t sim,
                                                              const std::string& norm,
                                                              double error) {
    table.addCell<std::int32_t>(static_cast<std::int32_t>(variable));
    table.addCell<std::uint64_t>(sim);
    table.addText(norm);
    table.addCell<double>(error);
    table.addText(runId);
  };

  const auto simulationCount = simulationCount_;
  for (std::size_t sim = 0; sim < simulationCount; ++sim) {
    logInfo() << "Analysis for simulation" << sim << configLabel.c_str() << ": absolute, relative";
    logInfo() << "--------------------------";

    // the copy of the cells which holds the simulation, and the fused simulation there
    const auto copy = sim / Cfg::NumSimulations;
    const auto fused = sim % Cfg::NumSimulations;

    using ErrorArrayT = std::array<double, NumQuantities>;
    using MeshIdArrayT = std::array<unsigned int, NumQuantities>;

    auto errLInfLocal = ErrorArrayT{-1.0};
    auto elemLInfLocal = MeshIdArrayT{0};
    auto analyticalLInfLocal = ErrorArrayT{-1.0};

    // also functional with an enabled NVHPC_AVOID_OMP
    const int numThreads = OpenMP::threadCount();
    assert(numThreads > 0);
    // Allocate one array per thread to avoid synchronization.
    auto errsLInfLocal = std::vector<ErrorArrayT>(numThreads, {-1});
    auto elemsLInfLocal = std::vector<MeshIdArrayT>(numThreads);
    auto analyticalsLInfLocal = std::vector<ErrorArrayT>(numThreads, {-1});
    // The integrals over the cells are exact sums, which depend neither on the threads nor on the
    // partition.
    numerical::ThreadSums errL1Sums(NumQuantities);
    numerical::ThreadSums errL2Sums(NumQuantities);
    numerical::ThreadSums analyticalL1Sums(NumQuantities);
    numerical::ThreadSums analyticalL2Sums(NumQuantities);

    // Note: We iterate over mesh cells by id to avoid
    // cells that are duplicates.
    std::vector<std::array<double, 3>> quadraturePointsXyz(NumQuadPoints);

    for (const auto& layer : layers) {
      const auto* secondaryInformation = layer->var<LTS::SecondaryInformation>();
      const auto* materialData = layer->var<LTS::Material>();
      const auto* dofsData = layer->var<LTS::Dofs>(Cfg());

#if !NVHPC_AVOID_OMP
      // Note: Adding default(none) leads error when using gcc-8
#pragma omp parallel for shared(elements,                                                          \
                                    vertices,                                                      \
                                    iniFields,                                                     \
                                    quadraturePoints,                                              \
                                    errsLInfLocal,                                                 \
                                    simulationTime,                                                \
                                    sim,                                                           \
                                    copy,                                                          \
                                    fused,                                                         \
                                    quadratureWeights,                                             \
                                    elemsLInfLocal,                                                \
                                    errL1Sums,                                                     \
                                    errL2Sums,                                                     \
                                    analyticalL1Sums,                                              \
                                    analyticalL2Sums,                                              \
                                    analyticalsLInfLocal) firstprivate(quadraturePointsXyz)
#endif
      for (std::size_t cell = 0; cell < layer->size(); ++cell) {
        if (secondaryInformation[cell].duplicate > 0 || secondaryInformation[cell].copyId != copy) {
          // skip duplicate cells, and the copies which hold other simulations
          continue;
        }
        const auto meshId = secondaryInformation[cell].meshId;
        const int curThreadId = OpenMP::threadId();

        alignas(Alignment) double numericalSolutionData[tensor::dofsQP<Cfg>::size()]{};
        alignas(Alignment) double analyticalSolutionData[NumQuadPoints * NumQuantities]{};

        auto numericalSolution = init::dofsQP<Cfg>::view::create(numericalSolutionData);
        auto analyticalSolution = yateto::DenseTensorView<2, double>(
            analyticalSolutionData, {NumQuadPoints, NumQuantities});

        // Needed to weight the integral. A curved cell weighs every point with the Jacobian
        // determinant there.
        const auto volume = MeshTools::volume(elements[meshId], vertices);
        const auto jacobiDet = 6 * volume;
        const auto transform = seissol::geometry::cellTransformOf(meshId, *meshReader_);
        const bool curved = meshReader_->geometryOrder() > 1;

        if (initialConditionType != seissol::initializer::parameters::InitializationType::Easi) {
          // Compute global position of quadrature points.
          transform->refToSpace(
              quadraturePoints.data(), quadraturePointsXyz.data(), quadraturePoints.size());

          // Evaluate analytical solution at quad. nodes
          const CellMaterialData& material = materialData[cell];
          iniFields[sim % iniFields.size()]->evaluate(simulationTime,
                                                      quadraturePointsXyz.data(),
                                                      quadraturePointsXyz.size(),
                                                      material,
                                                      analyticalSolution);
        } else {
          // by element, point, quantity and field, as projectEasiFields gives them
          const auto fieldCount = easiFields.files.size();
          const auto field = easiFields.fileOfSimulation[sim];
          for (std::size_t i = 0; i < NumQuadPoints; ++i) {
            for (std::size_t j = 0; j < quantityCount; ++j) {
              analyticalSolution(i, j) =
                  data.at(((meshId * NumQuadPoints + i) * quantityCount + j) * fieldCount + field);
            }
          }
        }

        // Evaluate numerical solution at quad. nodes
        runtime::kernel::evalAtQP krnl;
        krnl.dofsQP = runtime::init::dofsQP::view(Variant, numericalSolutionData);
        krnl.Q = runtime::init::Q::view(Variant, dofsData[cell]);
        krnl.execute(Variant);

        const auto numSub = seissol::multisim::simtensor<Cfg>(numericalSolution, fused);

        auto errL1Cell = ErrorArrayT{0.0};
        auto errL2Cell = ErrorArrayT{0.0};
        auto analyticalL1Cell = ErrorArrayT{0.0};
        auto analyticalL2Cell = ErrorArrayT{0.0};
        for (size_t i = 0; i < NumQuadPoints; ++i) {
          const auto curWeight =
              (curved ? std::abs(
                            transform
                                ->refToSpaceJacobian(seissol::geometry::CellTransform::VectorEigenT(
                                    quadraturePoints[i].data()))
                                .determinant())
                      : jacobiDet) *
              quadratureWeights[i];
          for (std::size_t v = 0; v < quantityCount; ++v) {
            const double curError = std::abs(numSub(i, v) - analyticalSolution(i, v));
            const double curAnalytical = std::abs(analyticalSolution(i, v));

            errL1Cell[v] += curWeight * curError;
            errL2Cell[v] += curWeight * curError * curError;
            analyticalL1Cell[v] += curWeight * curAnalytical;
            analyticalL2Cell[v] += curWeight * curAnalytical * curAnalytical;

            if (curError > errsLInfLocal[curThreadId][v]) {
              errsLInfLocal[curThreadId][v] = curError;
              elemsLInfLocal[curThreadId][v] = meshId;
            }
            analyticalsLInfLocal[curThreadId][v] =
                std::max(curAnalytical, analyticalsLInfLocal[curThreadId][v]);
          }
        }
        for (std::size_t v = 0; v < quantityCount; ++v) {
          errL1Sums.own()[v] += errL1Cell[v];
          errL2Sums.own()[v] += errL2Cell[v];
          analyticalL1Sums.own()[v] += analyticalL1Cell[v];
          analyticalL2Sums.own()[v] += analyticalL2Cell[v];
        }
      }
    }

    for (int i = 0; i < numThreads; ++i) {
      for (std::size_t v = 0; v < quantityCount; ++v) {
        if (errsLInfLocal[i][v] > errLInfLocal[v]) {
          errLInfLocal[v] = errsLInfLocal[i][v];
          elemLInfLocal[v] = elemsLInfLocal[i][v];
        }
        analyticalLInfLocal[v] = std::max(analyticalsLInfLocal[i][v], analyticalLInfLocal[v]);
      }
    }

    const auto& comm = mpi.comm();

    // Reduce error over all MPI ranks.
    const auto errL1MPI = numerical::sumOverRanks(errL1Sums);
    const auto errL2MPI = numerical::sumOverRanks(errL2Sums);
    const auto analyticalL1MPI = numerical::sumOverRanks(analyticalL1Sums);
    const auto analyticalL2MPI = numerical::sumOverRanks(analyticalL2Sums);

    // Find maximum element and its location: the error and its rank.
    auto errLInfRecv = std::array<std::pair<double, int>, errLInfLocal.size()>{};
    for (size_t i = 0; i < errLInfLocal.size(); ++i) {
      errLInfRecv[i] = {errLInfLocal[i], mpi.rank()};
    }
    mpi.allreduceContainer(errLInfRecv, MPI_MAXLOC, comm);

    auto analyticalLInfMPI = analyticalLInfLocal;
    mpi.reduceContainer(analyticalLInfMPI, MPI_MAX, 0, comm);

    for (std::size_t i = 0; i < quantityCount; ++i) {
      CoordinateT centerSend{};
      MeshTools::center(elements[elemLInfLocal[i]], vertices, centerSend);

      if (mpi.rank() == errLInfRecv[i].second && errLInfRecv[i].second != 0) {
        MPI_Send(centerSend.data(), 3, MPI_DOUBLE, 0, i, comm);
      }

      if (mpi.rank() == 0) {
        CoordinateT centerRecv{};
        if (errLInfRecv[i].second == 0) {
          std::copy_n(centerSend.begin(), 3, centerRecv.begin());
        } else {
          MPI_Recv(
              centerRecv.data(), 3, MPI_DOUBLE, errLInfRecv[i].second, i, comm, MPI_STATUS_IGNORE);
        }

        const auto errL1 = errL1MPI[i];
        const auto errL2 = std::sqrt(errL2MPI[i]);
        const auto errLInf = errLInfRecv[i].first;
        const auto errL1Rel = relativeTo(analyticalL1MPI[i], errL1);
        const auto errL2Rel = std::sqrt(relativeTo(analyticalL2MPI[i], errL2MPI[i]));
        const auto errLInfRel = relativeTo(analyticalLInfMPI[i], errLInf);
        logInfo() << "L1  , var[" << i << "] =\t" << errL1 << "\t" << errL1Rel;
        logInfo() << "L2  , var[" << i << "] =\t" << errL2 << "\t" << errL2Rel;
        logInfo() << "LInf, var[" << i << "] =\t" << errLInf << "\t" << errLInfRel << "at rank "
                  << errLInfRecv[i].second << "\tat [" << centerRecv[0] << ",\t" << centerRecv[1]
                  << ",\t" << centerRecv[2] << "\t]";
        addObservation(i, sim, "L1", errL1);
        addObservation(i, sim, "L2", errL2);
        addObservation(i, sim, "LInf", errLInf);
        addObservation(i, sim, "L1_rel", errL1Rel);
        addObservation(i, sim, "L2_rel", errL2Rel);
        addObservation(i, sim, "LInf_rel", errLInfRel);
      }
    }
  }

  if (mpi.rank() == 0) {
    run_.writtenFiles().add(fileName, "analysis");
    table.writeFile(fileName);
  }
}
} // namespace seissol::writer
