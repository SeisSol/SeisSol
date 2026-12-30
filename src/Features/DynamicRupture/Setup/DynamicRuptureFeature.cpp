// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DynamicRuptureFeature.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h" // IWYU pragma: keep
#include "Core/Geometry/MeshReader.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Monitoring/RunSummary.h"
#include "Core/Parallel/MPI.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/Feature.h"
#include "Core/TimeStepping/Layout/MeshLayout.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Output/OutputManager.h"
#include "Features/DynamicRupture/Output/PickpointOutput.h"
#include "Features/DynamicRupture/Setup/DynamicRuptureMatrices.h"
#include "Features/DynamicRupture/Setup/Factory.h"
#include "Features/DynamicRupture/Setup/Initializer/BaseDRInitializer.h"
#include "Features/DynamicRupture/Solver/DynamicRuptureRecorder.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "WavePropagation/Output/DofSync.h"

#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mpi.h>
#include <optional>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::dr {

namespace {
/**
 * Moves the faces of the copy layers in `faces` to the interior layers of their time clusters:
 * where the two layers hold fewer than `threshold` faces together; without a threshold, where the
 * cells of `layout` are combined. By default, the faces of a cluster thus follow its cells: once
 * the interior cells wait for the halo with the copy cells, nothing is lost by letting the interior
 * faces wait for it as well. Collective.
 */
void combineLayers(const solver::FaceLayout& layout,
                   const std::optional<std::size_t>& threshold,
                   std::vector<std::vector<std::size_t>>& faces) {
  const bool combine =
      threshold.has_value() ? threshold.value() > 0 : !layout.combined.copyLayers.empty();
  if (!combine) {
    return;
  }
  const auto copyLayers =
      threshold.has_value()
          ? seissol::initializer::faceLayersBelow(faces, layout.colorMap, threshold.value())
          : layout.combined.copyLayers;
  const auto moved = Mpi::mpi.allreduce(
      seissol::initializer::combineCopyInteriorDR(faces, layout.colorMap, copyLayers), MPI_SUM);
  if (threshold.has_value()) {
    logInfo() << "Combined the copy and interior fault faces of" << moved
              << "clusters over all ranks (fewer than" << threshold.value()
              << "faces together, SEISSOL_ICCOMBINE_DR).";
  } else {
    logInfo() << "Combined the copy and interior fault faces of" << moved
              << "clusters over all ranks (where their cells are combined).";
  }
}
} // namespace

DynamicRuptureFeature::DynamicRuptureFeature(
    RunContext& run,
    const seissol::initializer::parameters::DRParameters& parameters,
    const geometry::MeshReader& mesh,
    const FaultOutputs& outputs,
    writer::DofSync& dofSync,
    std::size_t copyCount,
    GlobalDataStore& globalData,
    double endTime)
    : modules_(run.modules()),
      parameters_(std::make_shared<seissol::initializer::parameters::DRParameters>(parameters)),
      energies_(storage_, globalData, outputs.stop), copyCount_(copyCount),
      combineThreshold_(run.env().getOptional<std::size_t>("ICCOMBINE_DR")) {
  logInfo() << "Initialize Friction Model";
  logInfo() << "Friction law:" << misc::frictionLawName(parameters_->frictionLawType) << "("
            << static_cast<int>(parameters_->frictionLawType) << ")";
  logInfo() << "Thermal pressurization:" << (parameters_->isThermalPressureOn ? "on" : "off");
  if (parameters_->weakeningExponent != 1) {
    logInfo() << "The friction falls to the weakened one with the exponent"
              << parameters_->weakeningExponent
              << "of the slip rate, as that of contacts that melt.";
  }
  if (std::isfinite(parameters_->weakeningTemperature)) {
    logInfo() << "Weakening temperature of the contacts on the fault:"
              << parameters_->weakeningTemperature
              << "K. The slip rate where the fault weakens falls as the shear zone warms up.";
  }
  logInfo() << "Dilatancy of the shear zone:" << (parameters_->isDilatancyOn ? "on" : "off");
  logInfo() << "Viscous flow of the shear zone:" << (parameters_->isViscousFlowOn ? "on" : "off");
  logInfo() << "Nonlinear radiation damping:" << (parameters_->isNonlinearDampingOn ? "on" : "off");
  logInfo() << "Prakash-Clifton regularization:"
            << (parameters_->isPrakashCliftonOn ? "on" : "off");
  logInfo() << "Drag of the roughness of the faults:"
            << (parameters_->isRoughnessDragOn ? "on" : "off");
  logInfo() << "Opening of the faults:" << (parameters_->isOpeningOn ? "on" : "off");
  if (parameters_->frictionTimeRule ==
      seissol::initializer::parameters::FrictionTimeRule::Collocation) {
    logInfo() << "The slip rate is a polynomial in time;" << parameters_->frictionTimeSweeps
              << "sweeps over the time points of a step find it.";
  }

  // the variables of the faces, their initial state and the friction law, as the friction law of
  // the parameters has them; the faults come from the mesh, their parameters from their files
  const auto factory =
      factory::getFactory(parameters_,
                          dr::initializer::FaultMesh{.mesh = mesh, .backmap = backmap_},
                          run.modelLoader());
  auto product = factory->produce();
  descriptor_ = std::move(product.storage);
  initializer_ = std::move(product.initializer);
  frictionLaw_ = std::move(isDeviceOn() ? product.frictionLawDevice : product.frictionLaw);
  output_ = std::make_unique<output::OutputManager>(
      std::move(product.output), run, *parameters_, outputs.writer, dofSync);
  // the outputs of the fault: its whole surface, which a run has at most once, and its receivers
  output_->setOutputs(outputs.elementwise.has_value() ? &outputs.elementwise.value() : nullptr,
                      outputs.pickpoints);

  clusters_.emplace(run, storage_, globalData, frictionLaw_, output_.get(), endTime);
}

void DynamicRuptureFeature::layoutFaces(const solver::FaceLayout& layout) {
  logInfo() << "Setting up DR...";

  auto drLayout = seissol::initializer::layoutDR(
      layout.colors.cells, layout.colors.ghostCells, layout.colorMap, layout.mesh);
  combineLayers(layout, combineThreshold_, drLayout);

  storage_.setName("dr");
  descriptor_->addTo(storage_);

  // a face of the fault is the face of its plus side, which may be a ghost cell: then the minus
  // side is on this rank, with the ghost cell as its neighbor; in the order of the fault and of the
  // copies of the cells
  const auto& fault = layout.mesh.getFault();
  std::vector<std::vector<seissol::initializer::FaceOfCell>> faultFaces(layout.colorMap.size());
  for (std::size_t color = 0; color < layout.colorMap.size(); ++color) {
    faultFaces[color].reserve(drLayout[color].size() * copyCount_);
    for (const auto meshFace : drLayout[color]) {
      const auto& face = fault[meshFace];
      const auto side = static_cast<std::uint8_t>(face.side);
      for (std::size_t copy = 0; copy < copyCount_; ++copy) {
        if (face.element.hasValue()) {
          faultFaces[color].push_back(seissol::initializer::FaceOfCell{
              .cell = layout.backmap.get(face.element.value(), copy), .side = side});
        } else {
          const auto minus = layout.backmap.get(face.neighborElement.value(), copy);
          const auto neighborSide = static_cast<std::uint8_t>(face.neighborSide);
          const auto plus =
              layout.cells.lookup<LTS::SecondaryInformation>(minus).faceNeighbors[neighborSide];
          faultFaces[color].push_back(seissol::initializer::FaceOfCell{.cell = plus, .side = side});
        }
      }
    }
  }
  seissol::initializer::layoutFaces(layout.cells, storage_, faultFaces);

  // where the faces of the faults of the mesh are, by their copies
  backmap_.setSize(fault.size(), copyCount_);
  const auto* zeroDR = storage_.var<DynamicRupture::FaceInformation>();
  for (auto& layer : storage_.leaves()) {
    auto* zeroDRLayer = layer.var<DynamicRupture::FaceInformation>();
    assert(layer.getIdentifier().halo != HaloType::Ghost || layer.size() == 0);
    for (std::size_t i = 0; i < layer.size(); ++i) {
      const auto cell = i / copyCount_;
      const auto copy = i % copyCount_;
      zeroDRLayer[i].meshFace = drLayout[layer.id()][cell];
      zeroDRLayer[i].copy = copy;
      // known before the clusters get set up, which make the faces that read ghost cells wait
      const auto& face = fault[drLayout[layer.id()][cell]];
      zeroDRLayer[i].readsGhost = !face.element.hasValue() || !face.neighborElement.hasValue();
      backmap_.addElement(layer.id(), zeroDR, zeroDRLayer, drLayout[layer.id()][cell], copy, i);
    }
  }

  if constexpr (isDeviceOn()) {
    sizeFaceScratchpads(storage_);
    storage_.allocateScratchPads(layout.scratchpads);
  }
}

void DynamicRuptureFeature::initModel(const geometry::MeshReader& mesh,
                                      LTS::Storage& cells,
                                      const LTS::Backmap& backmap) {
  if (parameters_->etaDamp != 1.0) {
    logWarning() << "The \"eta damp\" (=" << parameters_->etaDamp
                 << ") has been enabled in the timeframe [0," << parameters_->etaDampEnd
                 << ") to mitigate quasi-divergent solutions in the "
                    "friction law. The results may not conform to the existing benchmarks (which "
                    "are (mostly) computed with \"eta damp\" = 1).";
  }

  seissol::initializer::initializeDynamicRuptureMatrices(mesh, cells, backmap, storage_);

  if (parameters_->isDynamicRuptureEnabled) {
    initializer_->initializeFault(storage_);
  }
}

void DynamicRuptureFeature::recordBatches(LTS::Storage& /*cells*/) { recordFaceBatches(storage_); }

void DynamicRuptureFeature::synchronizeTo(seissol::initializer::AllocationPlace place,
                                          void* stream) {
  storage_.synchronizeTo(place, stream);
}

void DynamicRuptureFeature::initOutputs(const solver::OutputSetup& setup) {
  if (parameters_->isDynamicRuptureEnabled) {
    output_->setInputParam(setup.mesh,
                           output::FaultOutputSetup{.simulationCount = setup.simulationCount,
                                                    .fusedCount = setup.fusedCount,
                                                    .minimumTimestep = setup.minimumTimestep,
                                                    .endTime = setup.endTime});
    output_->setLtsData(setup.cells, setup.backmap, storage_);
    output_->setBackupTimeStamp(setup.backupTimeStamp);
    output_->init();
    if (storage_.has<LTSRateAndState::UnconvergedSlipRates>()) {
      convergence_.emplace(modules_, *parameters_, setup.mesh, storage_);
    }
    cohesiveZone_.emplace(modules_, setup.mesh, storage_, setup.simulationCount);
    // (a restart loads its checkpoint later: the faults are in the state before the rupture)
    cohesiveZone_->expect(*parameters_);
  }
}

void DynamicRuptureFeature::startOutputs(double /*time*/) { output_->startPickpointOutput(); }

void DynamicRuptureFeature::registerCheckpoint(
    io::instance::checkpoint::CheckpointManager& checkpoint, LTS::Storage& cells) {
  checkpoint.setFrictionLaw(static_cast<std::size_t>(parameters_->frictionLawType));
  // a face of the fault is identified by its plus side (see Faces), on every rank it is on
  checkpoint.registerStorage(
      "dynrup", storage_, seissol::initializer::faceIdentifiers(cells, storage_, copyCount_));
  descriptor_->registerCheckpointVariables(checkpoint, storage_);
}

void DynamicRuptureFeature::summarize(monitoring::RunSummary& summary) {
  if (convergence_.has_value()) {
    summary["faults"]["unconverged"] = convergence_->summary();
  }
  if (cohesiveZone_.has_value()) {
    summary["faults"]["expectedCohesiveZone"] = cohesiveZone_->expected();
    summary["faults"]["cohesiveZone"] = cohesiveZone_->summary();
  }
}

} // namespace seissol::dr
