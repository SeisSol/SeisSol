// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_SOLVER_FACEOUTPUTS_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_SOLVER_FACEOUTPUTS_T_H_

// What the cells of a layer leave on their faces, a device writes with one kernel for all of it, or
// with one for each kind of output (kernels::FaceOutputs). Both are checked here against the
// kernels of the host, on faces that take each kind, and in both kinds of steps: the first one of
// those that a neighbor with a larger time step takes at once, and one after it. Whatever a face
// does not take has to stay as it was.

#include <doctest.h>

#ifdef ACL_DEVICE

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/GlobalData.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/TimeStepping/Actor/StepParams.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Solver/FaceOutputs.h"
#include "WavePropagation/Solver/FaceTraces.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Substeps.h"

#include <Device/device.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <random>
#include <type_traits>
#include <utility>
#include <vector>
#include <yateto.h>

namespace seissol::unit_test {

namespace faceoutputstest {

/// Values that start where the kernels of the host take their operands.
template <typename RealT, std::size_t Size>
struct alignas(Alignment) Field {
  std::array<RealT, Size> values{};
};

/// The cells of a layer after their predictor, and what is on their faces.
template <typename Cfg>
struct Layer {
  using real = Real<Cfg>;
  using Solver = kernels::SolverOf<Cfg>;
  static constexpr std::size_t BufferSize =
      std::max<std::size_t>(MaxSubsteps * Solver::FaceTraceSize, Solver::FaceDerivativesSize);

  // per cell; its four traces lie one after the other
  std::vector<Field<real, Solver::IntegralsSize>> integrals;
  std::vector<Field<real, Solver::DerivativesSize>> derivatives;
  std::vector<Field<real, Cell::NumFaces * Solver::FaceTraceSize>> traces;
  // per face, the faces of a cell one after the other
  std::vector<Field<real, BufferSize>> buffers;
  std::vector<Field<real, tensor::faceDisplacement<Cfg>::size()>> displacements;
};

/// What a face takes beside the trace of the time integral.
struct FaceNeeds {
  std::optional<BufferType> buffer;
  bool moves{false};
};

/// A layer whose faces take, in turn, each of the outputs, with a displacement and without one.
constexpr std::size_t Kinds = 5;
constexpr std::size_t Cells = 2 * Kinds + 1;
inline std::array<FaceNeeds, Cells * Cell::NumFaces> needsOfLayer() {
  constexpr std::array<std::optional<BufferType>, Kinds> Buffers{std::nullopt,
                                                                 BufferType::StepIntegrals,
                                                                 BufferType::Derivatives,
                                                                 BufferType::AccumulatedIntegrals,
                                                                 BufferType::SubstepIntegrals};
  std::array<FaceNeeds, Cells * Cell::NumFaces> needs{};
  for (std::size_t cell = 0; cell < Cells; ++cell) {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      needs[cell * Cell::NumFaces + face] = {.buffer = Buffers[(cell + face) % Kinds],
                                             .moves = (cell / Kinds + face) % 2 == 1};
    }
  }
  return needs;
}

template <typename Cfg>
Layer<Cfg> randomLayer() {
  using real = Real<Cfg>;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20270102);
  std::normal_distribution<double> gauss(0.0, 1.0);
  const auto random = [&](auto& fields, std::size_t count) {
    fields.resize(count);
    for (auto& field : fields) {
      std::generate(
          field.values.begin(), field.values.end(), [&] { return static_cast<real>(gauss(rng)); });
    }
  };
  // the rows of a tensor after those of the basis are padding, which holds zeros
  const auto clearPadding = [](auto view, std::size_t modes) {
    view.forall([&](const auto* entry, real& value) {
      value = entry[multisim::BasisDim<Cfg>] < modes ? value : 0;
    });
  };

  Layer<Cfg> layer;
  random(layer.integrals, Cells);
  random(layer.derivatives, Cells);
  random(layer.traces, Cells);
  random(layer.buffers, Cells * Cell::NumFaces);
  random(layer.displacements, Cells * Cell::NumFaces);
  for (std::size_t cell = 0; cell < Cells; ++cell) {
    clearPadding(init::I<Cfg>::view::create(layer.integrals[cell].values.data()),
                 kernels::getNumberOfBasisFunctions(Cfg::ConvergenceOrder));
    if constexpr (Cfg::Solver != SolverType::STP) {
      // every derivative has the modes of one order less, unless a source keeps all of them
      constexpr bool KeepsModes = tensor::dQ<Cfg>::Size[1] == tensor::dQ<Cfg>::Size[0];
      [&]<std::size_t... Members>(std::index_sequence<Members...> /*members*/) {
        (clearPadding(init::dQ<Cfg>::template view<Members>::create(
                          layer.derivatives[cell].values.data() +
                          yateto::computeFamilySize<tensor::dQ<Cfg>>(1, Members)),
                      kernels::getNumberOfBasisFunctions(Cfg::ConvergenceOrder -
                                                         (KeepsModes ? 0 : Members))),
         ...);
      }(std::make_index_sequence<yateto::numFamilyMembers<tensor::dQ<Cfg>>()>());
    }
  }
  return layer;
}

/// The `count` steps of a neighbor within one of the cells.
template <typename Cfg>
kernels::Substeps<Cfg> substepsOf(std::size_t count) {
  solver::StepParams params{};
  params.timeStepSize = 0.7;
  params.neighborSubstepCount = count;
  const double size = params.timeStepSize / static_cast<double>(count);
  for (std::size_t substep = 0; substep < count; ++substep) {
    const double start = size * static_cast<double>(substep);
    params.neighborSubsteps[substep] = {.start = start, .end = start + size};
  }
  return kernels::Substeps<Cfg>(params);
}

/// What the faces have to have after the step, by the kernels of the host.
template <typename Cfg>
Layer<Cfg> writeOnHost(Layer<Cfg> layer, bool resetBuffers, std::size_t substepCount) {
  using real = Real<Cfg>;
  using Solver = kernels::SolverOf<Cfg>;
  const auto needs = needsOfLayer();
  const auto substeps = substepsOf<Cfg>(substepCount);
  for (std::size_t cell = 0; cell < Cells; ++cell) {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      const auto index = cell * Cell::NumFaces + face;
      real* trace = layer.traces[cell].values.data() + face * Solver::FaceTraceSize;
      real* buffer = layer.buffers[index].values.data();

      kernel::faceTrace<Cfg> traceKrnl;
      traceKrnl.bindGlobals(seissol::Pool<Cfg>::host());
      traceKrnl.I = layer.integrals[cell].values.data();
      traceKrnl.faceTrace = trace;
      traceKrnl.execute(face);

      const auto& type = needs[index].buffer;
      if (type == BufferType::Derivatives || type == BufferType::SubstepIntegrals) {
        kernel::faceDerivatives<Cfg> derivativesKrnl;
        derivativesKrnl.bindGlobals(seissol::Pool<Cfg>::host());
        const real* derivatives = layer.derivatives[cell].values.data();
        if constexpr (requires { derivativesKrnl.spaceTimePredictor; }) {
          derivativesKrnl.spaceTimePredictor = derivatives;
        } else {
          for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
            derivativesKrnl.dQ(i) = derivatives + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
          }
        }
        Field<real, Solver::FaceDerivativesSize> ofSubsteps;
        real* faceDerivatives = type == BufferType::Derivatives ? buffer : ofSubsteps.values.data();
        kernels::bindFaceDerivatives<Cfg>(derivativesKrnl, faceDerivatives);
        derivativesKrnl.execute(face);
        for (std::size_t substep = 0;
             type == BufferType::SubstepIntegrals && substep < substeps.count;
             ++substep) {
          kernel::faceDerivativesAtTime<Cfg> integrationKrnl;
          integrationKrnl.faceTraceNeighbor = buffer + substep * Solver::FaceTraceSize;
          kernels::bindFaceDerivatives<Cfg>(integrationKrnl,
                                            static_cast<const real*>(faceDerivatives));
          for (std::size_t k = 0; k < Cfg::ConvergenceOrder; ++k) {
            integrationKrnl.power(k) = substeps.coeffs[substep].state[k];
          }
          integrationKrnl.execute();
        }
      } else if (type.has_value()) {
        const bool adds = type == BufferType::AccumulatedIntegrals && !resetBuffers;
        for (std::size_t i = 0; i < Solver::FaceTraceSize; ++i) {
          buffer[i] = (adds ? buffer[i] : 0) + trace[i];
        }
      }

      if (needs[index].moves) {
        kernel::addVelocity<Cfg> displacementKrnl;
        displacementKrnl.bindGlobals(seissol::Pool<Cfg>::host());
        displacementKrnl.faceTrace = trace;
        displacementKrnl.faceDisplacement = layer.displacements[index].values.data();
        displacementKrnl.execute();
      }
    }
  }
  return layer;
}

/// What a device makes of the layer, with one kernel for all outputs (`merged`) or one for each.
template <typename Cfg>
Layer<Cfg>
    writeOnDevice(Layer<Cfg> layer, bool merged, bool resetBuffers, std::size_t substepCount) {
  using real = Real<Cfg>;
  using Solver = kernels::SolverOf<Cfg>;
  const auto& device = ::device::DeviceInstance::instance();
  const auto bytesOf = [](const auto& fields) { return fields.size() * sizeof(fields[0]); };
  const auto upload = [&](const auto& fields) {
    using FieldT = std::decay_t<decltype(fields)>::value_type;
    auto* target = static_cast<FieldT*>(device.api().allocGlobMem(bytesOf(fields)));
    memory::memcopyTyped(target,
                         fields.data(),
                         fields.size(),
                         memory::Memkind::DeviceGlobalMemory,
                         memory::Memkind::Standard);
    return target;
  };
  auto* integrals = upload(layer.integrals);
  auto* derivatives = upload(layer.derivatives);
  auto* traces = upload(layer.traces);
  auto* buffers = upload(layer.buffers);
  auto* displacements = upload(layer.displacements);

  std::vector<real*> integralPtrs(Cells);
  std::vector<real*> derivativePtrs(Cells);
  for (std::size_t cell = 0; cell < Cells; ++cell) {
    integralPtrs[cell] = reinterpret_cast<real*>(integrals + cell);
    derivativePtrs[cell] = reinterpret_cast<real*>(derivatives + cell);
  }
  const auto needs = needsOfLayer();
  kernels::FaceOutputBatches<Cfg> batches(integralPtrs, derivativePtrs);
  for (std::size_t cell = 0; cell < Cells; ++cell) {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      const auto index = cell * Cell::NumFaces + face;
      batches.set(cell,
                  face,
                  reinterpret_cast<real*>(traces + cell) + face * Solver::FaceTraceSize,
                  needs[index].buffer,
                  reinterpret_cast<real*>(buffers + index),
                  needs[index].moves ? reinterpret_cast<real*>(displacements + index) : nullptr);
    }
  }
  recording::ConditionalTable table;
  batches.record(table, merged);

  memory::ManagedAllocator allocator;
  GlobalData<Cfg> globalData{};
  initializer::GlobalDataInitializerOnDevice::init<Cfg>(
      globalData, allocator, memory::Memkind::DeviceGlobalMemory);
  kernels::FaceOutputs<Cfg> outputs;
  outputs.setGlobalData(globalData);
  parallel::runtime::StreamRuntime runtime;
  outputs.writeBatched(table, resetBuffers, substepsOf<Cfg>(substepCount), runtime);
  runtime.wait();

  const auto download = [&](auto& fields, auto* source) {
    device.api().copyFrom(fields.data(), source, bytesOf(fields));
    device.api().freeGlobMem(source);
  };
  download(layer.integrals, integrals);
  download(layer.derivatives, derivatives);
  download(layer.traces, traces);
  download(layer.buffers, buffers);
  download(layer.displacements, displacements);
  return layer;
}

/// Compares the entries of a tensor of reals `RealT`, not what pads them.
template <typename RealT, typename ViewT>
void checkTensor(const char* name, ViewT result, ViewT expected) {
  CAPTURE(name);
  double largest = 0;
  double difference = 0;
  expected.forall([&](const auto* entry, auto& value) {
    largest = std::max(largest, std::abs(static_cast<double>(value)));
    difference = std::max(difference, std::abs(static_cast<double>(result[entry]) - value));
  });
  REQUIRE(largest > 0);
  CHECK(difference <= 500 * std::numeric_limits<RealT>::epsilon() * largest);
}

template <typename Cfg>
void checkOnDevice(bool merged, bool resetBuffers, std::size_t substepCount) {
  using real = Real<Cfg>;
  using Solver = kernels::SolverOf<Cfg>;
  const auto before = randomLayer<Cfg>();
  auto expected = writeOnHost<Cfg>(before, resetBuffers, substepCount);
  auto result = writeOnDevice<Cfg>(before, merged, resetBuffers, substepCount);

  const auto needs = needsOfLayer();
  for (std::size_t cell = 0; cell < Cells; ++cell) {
    CHECK(result.integrals[cell].values == before.integrals[cell].values);
    CHECK(result.derivatives[cell].values == before.derivatives[cell].values);
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      CAPTURE(cell);
      CAPTURE(face);
      const auto traceOf = [&](auto& layer) {
        return init::faceTrace<Cfg>::view::create(layer.traces[cell].values.data() +
                                                  face * Solver::FaceTraceSize);
      };
      checkTensor<real>("trace", traceOf(result), traceOf(expected));

      const auto index = cell * Cell::NumFaces + face;
      auto& buffer = result.buffers[index].values;
      auto& expectedBuffer = expected.buffers[index].values;
      if (!needs[index].buffer.has_value()) {
        CHECK(buffer == before.buffers[index].values);
      } else if (needs[index].buffer == BufferType::Derivatives) {
        [&]<std::size_t... Members>(std::index_sequence<Members...> /*members*/) {
          const auto memberOf = [&]<std::size_t Member>(auto& values) {
            return init::faceDerivatives<Cfg>::template view<Member>::create(
                values.data() + yateto::computeFamilySize<tensor::faceDerivatives<Cfg>>(1, Member));
          };
          (checkTensor<real>("trace of a derivative",
                             memberOf.template operator()<Members>(buffer),
                             memberOf.template operator()<Members>(expectedBuffer)),
           ...);
        }(std::make_index_sequence<yateto::numFamilyMembers<tensor::faceDerivatives<Cfg>>()>());
      } else {
        const auto count = needs[index].buffer == BufferType::SubstepIntegrals ? substepCount : 1;
        for (std::size_t i = 0; i < count; ++i) {
          const auto offset = i * Solver::FaceTraceSize;
          checkTensor<real>("buffer",
                            init::faceTrace<Cfg>::view::create(buffer.data() + offset),
                            init::faceTrace<Cfg>::view::create(expectedBuffer.data() + offset));
        }
        // (what lies behind the traces)
        const auto written = count * Solver::FaceTraceSize;
        CHECK(std::equal(buffer.begin() + written,
                         buffer.end(),
                         before.buffers[index].values.begin() + written));
      }

      auto& displacement = result.displacements[index].values;
      if (needs[index].moves) {
        checkTensor<real>(
            "displacement",
            init::faceDisplacement<Cfg>::view::create(displacement.data()),
            init::faceDisplacement<Cfg>::view::create(expected.displacements[index].values.data()));
      } else {
        CHECK(displacement == before.displacements[index].values);
      }
    }
  }
}

} // namespace faceoutputstest

TEST_CASE("Devices write what cells leave on their faces as the host does" *
          doctest::test_suite("kernel")) {
  const auto& device = ::device::DeviceInstance::instance();
  device.api().setDevice(0);
  device.api().initialize();
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    CAPTURE(configName(configValue(configIdOf<Cfg>())));
    for (const bool merged : {false, true}) {
      for (std::size_t substepCount = 1; substepCount <= MaxSubsteps; ++substepCount) {
        for (const bool resetBuffers : {false, true}) {
          if (!merged || kernels::MergesFaceOutputs<Cfg>) {
            CAPTURE(merged);
            CAPTURE(resetBuffers);
            CAPTURE(substepCount);
            faceoutputstest::checkOnDevice<Cfg>(merged, resetBuffers, substepCount);
          }
        }
      }
    }
  });
}

TEST_CASE_TEMPLATE("Small layers take one kernel for all outputs on their faces" *
                       doctest::test_suite("kernel"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using real = Real<Cfg>;
  using Batches = kernels::FaceOutputBatches<Cfg>;
  real trace{};
  real buffer{};
  // the derivatives of the cells lie one after the other, but for the last one behind a gap
  const auto merges =
      [&](std::size_t cells, std::optional<BufferType> type, real* target, std::size_t gap = 0) {
        std::vector<real> derivatives(cells + gap);
        std::vector<real*> ofCells(cells);
        for (std::size_t cell = 0; cell < cells; ++cell) {
          ofCells[cell] = &derivatives[cell + 1 == cells ? cell + gap : cell];
        }
        Batches batches(ofCells, ofCells);
        batches.set(cells - 1, 2, &trace, type, target, nullptr);
        return batches.merges();
      };
  constexpr bool Has = kernels::MergesFaceOutputs<Cfg>;
  CHECK(merges(5, BufferType::Derivatives, &buffer) == Has);
  CHECK(merges(5, BufferType::SubstepIntegrals, &buffer) == Has);
  CHECK(merges(Batches::MostMergedCells, BufferType::AccumulatedIntegrals, &buffer) == Has);
  // more cells than pay
  CHECK_FALSE(merges(Batches::MostMergedCells + 1, BufferType::Derivatives, &buffer));
  // nothing but the traces, which a neighbor at the same step reads where they are
  CHECK_FALSE(merges(5, std::nullopt, nullptr));
  CHECK_FALSE(merges(5, BufferType::StepIntegrals, &trace));
  // derivatives that the kernel does not find by the number of the cell
  CHECK_FALSE(merges(5, BufferType::Derivatives, &buffer, 1));
  // cells that keep their derivatives to themselves, down to a single one
  for (const std::size_t cells : {1, 5}) {
    CAPTURE(cells);
    std::vector<real> integrals(cells);
    std::vector<real*> ofCells(cells);
    for (std::size_t cell = 0; cell < cells; ++cell) {
      ofCells[cell] = &integrals[cell];
    }
    Batches batches(ofCells, std::vector<real*>(cells, nullptr));
    batches.set(cells - 1, 2, &trace, BufferType::AccumulatedIntegrals, &buffer, nullptr);
    CHECK_FALSE(batches.merges());
  }
}

} // namespace seissol::unit_test

#endif // ACL_DEVICE

#endif // SEISSOL_TESTS_WAVEPROPAGATION_SOLVER_FACEOUTPUTS_T_H_
