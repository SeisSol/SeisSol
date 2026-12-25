// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DynamicRuptureFeature.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"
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
#include "Features/DynamicRupture/Solver/FaultConfigBoundary.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "WavePropagation/Output/DofSync.h"
#include "WavePropagation/Setup/MaterialPoints.h"
#include "WavePropagation/Solver/Solver.h"

#include <algorithm>
#include <array>
#include <cassert>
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

/// Whether a face of a fault needs what follows from the material of a side in the configuration
/// `config` that is not its own, so that FaultSides holds the side of a ghost cell as well.
bool faceNeedsMaterialOf(ConfigId config) {
  return dispatchConfig(config,
                        [](auto cfg) { return kernels::TransportsMoreThanState<decltype(cfg)>; });
}

/// Where the cells of the two sides of the fault face `face` of the mesh are, in the copy `copy` of
/// the cells: that of the plus side, then that of the minus side. One of them may be a ghost cell.
std::array<seissol::initializer::StoragePosition, 2>
    cellsOfSides(const solver::FaceLayout& layout, const Fault& face, std::size_t copy) {
  const auto across = [&](const seissol::initializer::StoragePosition& cell, std::int8_t side) {
    return layout.cells.lookup<LTS::SecondaryInformation>(cell).faceNeighbors[side];
  };
  if (face.element.hasValue()) {
    const auto plus = layout.backmap.get(face.element.value(), copy);
    return {plus, across(plus, face.side)};
  }
  const auto minus = layout.backmap.get(face.neighborElement.value(), copy);
  return {across(minus, face.neighborSide), minus};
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
    double endTime,
    seissol::initializer::MaterialSource materialSource)
    : parameters_(std::make_shared<seissol::initializer::parameters::DRParameters>(parameters)),
      energies_(storage_, sides_, globalData, outputs.stop), copyCount_(copyCount),
      combineThreshold_(run.env().getOptional<std::size_t>("ICCOMBINE_DR")),
      materialSource_(std::move(materialSource)), loader_(run.modelLoader()) {
  logInfo() << "Initialize Friction Model";
  logInfo() << "Friction law:" << misc::frictionLawName(parameters_->frictionLawType) << "("
            << static_cast<int>(parameters_->frictionLawType) << ")";
  logInfo() << "Thermal pressurization:" << (parameters_->isThermalPressureOn ? "on" : "off");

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

  clusters_.emplace(run, storage_, sides_, globalData, frictionLaw_, output_.get(), endTime);
}

void DynamicRuptureFeature::layoutFaces(const solver::FaceLayout& layout) {
  logInfo() << "Setting up DR...";

  auto drLayout = seissol::initializer::layoutDR(
      layout.colors.cells, layout.colors.ghostCells, layout.colorMap, layout.mesh, faultConfig);
  combineLayers(layout, combineThreshold_, drLayout);

  storage_.setName("dr");
  descriptor_->addTo(storage_);
  sides_.setName("dr-sides");
  FaultSides::addTo(sides_);

  // a face of the fault is the face of its plus side, which may be a ghost cell: then the minus
  // side is on this rank, with the ghost cell as its neighbor; in the order of the fault and of the
  // copies of the cells
  const auto& fault = layout.mesh.getFault();
  using FacesOfLayers = std::vector<std::vector<seissol::initializer::FaceOfCell>>;
  FacesOfLayers faultFaces(layout.colorMap.size());
  // the sides whose cell computes in another configuration than the face, in the layer of the cell;
  // that of a ghost cell only where the face needs something of it, in the copy layer
  FacesOfLayers sideFaces(layout.colorMap.size());
  std::vector<std::vector<FaultSideInformation>> sideInformation(layout.colorMap.size());
  // what is known of the faces with the layout: before the clusters get set up, which wait for the
  // cells of both sides
  std::vector<std::vector<DRFaceInformation>> faceInformation(layout.colorMap.size());
  std::vector<std::vector<std::array<seissol::initializer::StoragePosition, 2>>> otherSides(
      layout.colorMap.size());
  for (std::size_t color = 0; color < layout.colorMap.size(); ++color) {
    const auto config = layout.colorMap.argument(color).config;
    faultFaces[color].reserve(drLayout[color].size() * copyCount_);
    faceInformation[color].reserve(drLayout[color].size() * copyCount_);
    otherSides[color].reserve(drLayout[color].size() * copyCount_);
    for (const auto meshFace : drLayout[color]) {
      const auto& face = fault[meshFace];
      const std::array sidesOfCells{static_cast<std::uint8_t>(face.side),
                                    static_cast<std::uint8_t>(face.neighborSide)};
      for (std::size_t copy = 0; copy < copyCount_; ++copy) {
        const auto cells = cellsOfSides(layout, face, copy);
        faultFaces[color].push_back(
            seissol::initializer::FaceOfCell{.cell = cells[0], .side = sidesOfCells[0]});

        auto& information = faceInformation[color].emplace_back();
        information.meshFace = meshFace;
        information.copy = copy;
        auto& positions = otherSides[color].emplace_back();
        for (std::size_t side = 0; side < cells.size(); ++side) {
          const auto cellColor = cells[side].color;
          const auto cellLayer = layout.colorMap.argument(cellColor);
          information.cellLayers[side] = cellColor;
          information.sideConfigs[side] = cellLayer.config;
          const bool onThisRank = cellLayer.halo != HaloType::Ghost;
          if (cellLayer.config != config && (onThisRank || faceNeedsMaterialOf(cellLayer.config))) {
            const auto sideColor =
                onThisRank ? cellColor
                           : layout.colorMap.colorId(seissol::initializer::LayerIdentifier(
                                 HaloType::Copy, cellLayer.config, cellLayer.lts));
            positions[side].color = sideColor;
            positions[side].cell = sideFaces[sideColor].size();
            sideFaces[sideColor].push_back(
                seissol::initializer::FaceOfCell{.cell = cells[side], .side = sidesOfCells[side]});
            sideInformation[sideColor].push_back(
                FaultSideInformation{.meshFace = meshFace,
                                     .copy = copy,
                                     .side = static_cast<std::uint8_t>(side),
                                     .onThisRank = onThisRank});
          }
        }
      }
    }
  }
  seissol::initializer::layoutFaces(layout.cells, storage_, faultFaces);
  seissol::initializer::layoutFaces(layout.cells, sides_, sideFaces);

  // where the faces of the faults of the mesh are, by their copies
  backmap_.setSize(fault.size(), copyCount_);
  const auto* zeroDR = storage_.var<DynamicRupture::FaceInformation>();
  for (auto& layer : storage_.leaves()) {
    auto* zeroDRLayer = layer.var<DynamicRupture::FaceInformation>();
    auto* otherSidesOfLayer = layer.var<DynamicRupture::OtherSides>();
    assert(layer.getIdentifier().halo != HaloType::Ghost || layer.size() == 0);
    for (std::size_t i = 0; i < layer.size(); ++i) {
      zeroDRLayer[i] = faceInformation[layer.id()][i];
      otherSidesOfLayer[i] = otherSides[layer.id()][i];
      backmap_.addElement(
          layer.id(), zeroDR, zeroDRLayer, zeroDRLayer[i].meshFace, zeroDRLayer[i].copy, i);
    }
  }
  for (auto& layer : sides_.leaves(Ghost)) {
    std::ranges::copy(sideInformation[layer.id()], layer.var<FaultSides::SideInformation>());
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

  seissol::initializer::initializeDynamicRuptureMatrices(
      mesh, cells, backmap, storage_, sides_, materialSource_, loader_);

  if (parameters_->isDynamicRuptureEnabled) {
    initializer_->initializeFault(storage_);
  }
}

void DynamicRuptureFeature::recordBatches(LTS::Storage& /*cells*/) {
  recordFaceBatches(storage_, sides_);
}

void DynamicRuptureFeature::synchronizeTo(seissol::initializer::AllocationPlace place,
                                          void* stream) {
  storage_.synchronizeTo(place, stream);
  sides_.synchronizeTo(place, stream);
}

void DynamicRuptureFeature::initOutputs(const solver::OutputSetup& setup) {
  if (parameters_->isDynamicRuptureEnabled) {
    output_->setInputParam(setup.mesh,
                           output::FaultOutputSetup{.simulationCount = setup.simulationCount,
                                                    .fusedCount = setup.fusedCount,
                                                    .minimumTimestep = setup.minimumTimestep,
                                                    .endTime = setup.endTime});
    output_->setLtsData(setup.cells, setup.backmap, storage_, sides_);
    output_->setBackupTimeStamp(setup.backupTimeStamp);
    output_->init();
  }
}

void DynamicRuptureFeature::startOutputs(double time) {
  output_->recordInitialPickpointOutput(time);
}

void DynamicRuptureFeature::registerCheckpoint(
    io::instance::checkpoint::CheckpointManager& checkpoint, LTS::Storage& cells) {
  checkpoint.setFrictionLaw(static_cast<std::size_t>(parameters_->frictionLawType));
  // a face of the fault is identified by its plus side (see Faces), on every rank it is on
  checkpoint.registerStorage(
      "dynrup", storage_, seissol::initializer::faceIdentifiers(cells, storage_, copyCount_));
  descriptor_->registerCheckpointVariables(checkpoint, storage_);
}

} // namespace seissol::dr
