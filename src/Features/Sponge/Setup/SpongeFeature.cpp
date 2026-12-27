// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "SpongeFeature.h"

#include "Core/Common/CompactOptional.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/DataTable.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/QueryGenerator.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/MPI.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/TimeManager.h"
#include "Features/Sponge/Solver/SpongeRecorder.h"
#include "Features/Sponge/Solver/SpongeStage.h"
#include "Features/Sponge/Solver/Storage.h"
#include "Features/Sponge/SpongeParameters.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mpi.h>
#include <string>
#include <type_traits>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::kernels {

namespace {

constexpr const char* DampingName = initializer::parameters::SpongeParameters::Damping;

/// The rates at which the waves of the cells `cells` decay at their vertices (four per cell, in
/// 1/s), as `model` from the file `fileName` gives them.
std::vector<double> evaluateRates(const initializer::CellToVertexArray& cells,
                                  data::DataReader& model,
                                  const std::string& fileName) {
  if (!data::suppliedParameters(model).contains(DampingName)) {
    logError() << "The easi file of the sponge," << fileName << ", does not supply" << DampingName
               << ", the rate at which the waves decay (in 1/s).";
  }

  std::vector<double> rates(cells.size * Cell::NumVertices);
  data::DataTable table(rates.size());
  initializer::bindPointSet(
      table,
      [&](std::size_t first, std::size_t count, double* xyz) {
        for (std::size_t i = 0; i < count; ++i) {
          const auto point = first + i;
          const auto vertices = cells.elementCoordinates(point / Cell::NumVertices);
          for (std::size_t d = 0; d < Cell::Dim; ++d) {
            xyz[i * Cell::Dim + d] = vertices[point % Cell::NumVertices](d);
          }
        }
      },
      [&](std::size_t first, std::size_t count, std::int32_t* out) {
        for (std::size_t i = 0; i < count; ++i) {
          out[i] = cells.elementGroups((first + i) / Cell::NumVertices);
        }
      });
  table.bindView(DampingName, data::Direction::Out, rates.data());
  data::evaluate(model, table, "the sponge");

  for (std::size_t point = 0; point < rates.size(); ++point) {
    // a wave that grew would blow up
    if (!(rates[point] >= 0) || !std::isfinite(rates[point])) {
      const auto position =
          cells.elementCoordinates(point / Cell::NumVertices)[point % Cell::NumVertices];
      logError() << "The easi file of the sponge," << fileName << ", gives a" << DampingName << "of"
                 << rates[point] << "at" << position(0) << position(1) << position(2)
                 << ", where it has to be finite and at least zero.";
    }
  }
  return rates;
}

/// Stores the rates `ratesOf(cell)` at the vertices of the `size` cells of a layer in
/// `layerRates`, and returns the largest one. (NVHPC 24.9 fails to compile the reduction within
/// the lambda of a `dispatchConfig`.)
template <typename RatesT, typename RatesOfT>
double storeRates(std::size_t size, RatesT* layerRates, const RatesOfT& ratesOf) {
  double maximum = 0;
#pragma omp parallel for schedule(static) reduction(max : maximum)
  for (std::size_t cell = 0; cell < size; ++cell) {
    const std::array<double, Cell::NumVertices> rates = ratesOf(cell);
    for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
      layerRates[cell][i] = static_cast<std::remove_extent_t<RatesT>>(rates[i]);
      maximum = std::max(maximum, rates[i]);
    }
  }
  return maximum;
}

} // namespace

SpongeFeature::SpongeFeature(RunContext& run,
                             initializer::parameters::SpongeParameters parameters,
                             GlobalDataStore& globalData)
    : run_(run), parameters_(std::move(parameters)), globalData_(globalData) {}

void SpongeFeature::addStorage(LTS::Storage& cells) {
  LTSSponge::addTo(cells, parameters_.enabled());
}

void SpongeFeature::addStages(seissol::solver::TimeManager& timeManager, LTS::Storage& cells) {
  if (!parameters_.enabled()) {
    return;
  }
  for (auto& layer : cells.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      if constexpr (!SpongeStage<Cfg>::Available) {
        logError() << "The sponge needs TensorForge on a device, which generates its kernel; this "
                      "build of SeisSol is without.";
      }
      timeManager.addCellStage(
          layer.id(),
          std::make_unique<SpongeStage<Cfg>>(run_.flopCounter(), globalData_.get<Cfg>(), layer));
    });
  }
}

void SpongeFeature::initModel(const geometry::MeshReader& mesh,
                              LTS::Storage& cells,
                              const LTS::Backmap& /*backmap*/) {
  if (!parameters_.enabled()) {
    return;
  }
  const auto& elements = mesh.getElements();
  std::vector<double> rates(elements.size() * Cell::NumVertices);
  if (!parameters_.fileName.empty()) {
    const auto model = run_.modelLoader()(parameters_.fileName, {"x", "y", "z"});
    rates = evaluateRates(
        initializer::CellToVertexArray::fromMeshReader(mesh), *model, parameters_.fileName);
  }

  // whether a cell belongs to the sponge: at some place in it, its waves decay
  const auto isInLayer = [&](std::size_t cell) {
    const auto layer = mesh.layerOf(elements[cell], parameters_.layers);
    return layer.has_value() && layer->damps();
  };
  std::vector<char> damped(elements.size());
  for (std::size_t cell = 0; cell < elements.size(); ++cell) {
    damped[cell] = static_cast<char>(isInLayer(cell) ||
                                     std::any_of(rates.begin() + cell * Cell::NumVertices,
                                                 rates.begin() + (cell + 1) * Cell::NumVertices,
                                                 [](double rate) { return rate > 0; }));
  }

  double maximum = 0;
  for (auto& layer : cells.leaves(Ghost)) {
    auto* cellInformation = layer.var<LTS::CellInformation>();
    const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
    const auto* material = layer.var<LTS::Material>();
    const auto ratesOf = [&](std::size_t cell) {
      const auto meshId = secondaryInformation[cell].meshId;
      std::array<double, Cell::NumVertices> cellRates{};
      std::copy_n(rates.begin() + meshId * Cell::NumVertices, Cell::NumVertices, cellRates.begin());
      // what the layer in front of the absorbing boundary adds, for the medium of the cell
      if (const auto layerOfCell = mesh.layerOf(elements[meshId], parameters_.layers);
          layerOfCell.has_value() && layerOfCell->damps()) {
        const auto& depths = mesh.getExtrudedCells()[elements[meshId].extruded.value()].depths;
        const auto speed = material[cell].local->getPWaveSpeed();
        for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
          cellRates[i] += layerOfCell->rate(speed, depths[i]);
        }
      }
      return cellRates;
    };
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      maximum =
          std::max(maximum, storeRates(layer.size(), layer.var<LTSSponge::Rate>(cfg), ratesOf));
    });
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      cellInformation[cell].spongeEnabled = damped[secondaryInformation[cell].meshId] != 0;
    }
  }

  // what the sponge covers: its cells, those of the mesh, and the faces of faults in it
  std::array<std::size_t, 3> counts{
      static_cast<std::size_t>(std::count(damped.begin(), damped.end(), 1)), damped.size(), 0};
  const auto isDamped = [&](const OptionalSize& cell) {
    return cell.hasValue() && damped[cell.value()] != 0;
  };
  for (const auto& face : mesh.getFault()) {
    // a face between two ranks is in the lists of both
    if (face.element.hasValue() && (isDamped(face.element) || isDamped(face.neighborElement))) {
      ++counts[2];
    }
  }
  Mpi::mpi.allreduceContainer(counts, MPI_SUM);
  logInfo() << "The sponge takes in" << counts[0] << "of" << counts[1]
            << "cells; the waves decay in it at up to" << Mpi::mpi.allreduce(maximum, MPI_MAX)
            << "1/s.";
  if (counts[0] == 0) {
    logWarning() << "The sponge is empty: the easi file" << parameters_.fileName << "gives a"
                 << DampingName << "of zero at all vertices of the mesh.";
  }
  if (counts[2] > 0) {
    logWarning() << counts[2]
                 << "faces of faults lie in the sponge, which takes the waves of a rupture there.";
  }
}

void SpongeFeature::recordBatches(LTS::Storage& cells) {
  if (parameters_.enabled()) {
    recordSponge(cells);
  }
}

} // namespace seissol::kernels
