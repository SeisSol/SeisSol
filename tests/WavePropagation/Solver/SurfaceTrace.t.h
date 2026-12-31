// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_SOLVER_SURFACETRACE_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_SOLVER_SURFACETRACE_T_H_

// On a device, a free surface with gravity can hand its cells the pressure of what it has moved as
// the trace of a neighbor (SurfaceHandsPressure). The step of a layer at such a surface, as the
// recorders set it up, is checked against the host, which moves the surface at its nodes, and adds
// the flux of its displacement to the one of the corrector.

#include <doctest.h>

#ifdef ACL_DEVICE

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Memory/Batch/BatchData.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/GlobalData.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/SimulationSettings.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "FaceOutputs.t.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/FaceOperators.h"
#include "WavePropagation/Physics/FaceTraces.h"
#include "WavePropagation/Physics/MaterialBuilders.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Physics/WeightApplication.h"
#include "WavePropagation/Setup/DeviceBatches.h"
#include "WavePropagation/Setup/FluxNumbers.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/FaceOutputs.h"
#include "WavePropagation/Solver/FaceTraces.h"
#include "WavePropagation/Solver/IntegralExchange.h"
#include "WavePropagation/Solver/LinearCK/GravitationalFreeSurfaceBC.h"
#include "WavePropagation/Solver/LocalBoundary.h"
#include "WavePropagation/Solver/LocalIntegrationRecorder.h"
#include "WavePropagation/Solver/NeighIntegrationRecorder.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverBatches.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"
#include "WavePropagation/Solver/Substeps.h"

#include <Device/device.h>
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

namespace seissol::unit_test {

namespace surfacetracetest {

/// A layer of cells at a free surface, most of the faces with gravity, after their predictor.
template <typename Cfg>
class CellsAtSurface {
  public:
  using real = Real<Cfg>;
  using Solver = kernels::SolverOf<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  /// So strong that the surface falls back within the step, and presses on the cells about as much
  /// as their waves do.
  static constexpr double Gravity = 5000;
  static constexpr double TimeStepWidth = 0.6;
  static constexpr std::size_t Count = faceoutputstest::Cells;
  /// What the faces of a cell lift into: its field, or with memory variables the extended one of
  /// the step.
  static constexpr std::size_t FieldSize =
      std::max<std::size_t>(tensor::Q<Cfg>::size(), kernels::size<tensor::Qext<Cfg>>());
  using Field = faceoutputstest::Field<real, FieldSize>;
  using Displacement = std::array<real, tensor::faceDisplacement<Cfg>::size()>;

  /// What the step makes of the surface, and what it adds to the cells through their faces.
  struct Result {
    std::vector<Displacement> displacements;
    std::vector<Field> updates;
  };

  CellsAtSurface() : states_(faceoutputstest::randomLayer<Cfg>()) {
    const initializer::LTSColorMap map(initializer::EnumLayer<HaloType>({HaloType::Interior}),
                                       initializer::EnumLayer<std::size_t>({0}),
                                       initializer::EnumLayer<ConfigId>({configIdOf<Cfg>()}));
    SimulationSettings settings(false, Cfg::NumSimulations, Cfg::NumSimulations);
    settings.weightAdjusted = AlwaysWeightAdjusted<Cfg>;
    LTS::addTo(storage_);
    LTS::addWavePropagation(storage_, settings);
    storage_.setLayerCount(map);
    storage_.fixate();
    layer().setNumberOfCells(Count);
    layer().template setEntrySize<LTS::Buffers>(sizeof(real) * Cell::NumFaces *
                                                Solver::FaceTraceSize * Count);
    layer().template setEntrySize<LTS::ZeroFaceTrace>(sizeof(real) * Solver::FaceTraceSize);
    storage_.allocateVariables();
    storage_.touchVariables();
    storage_.allocateBuckets();
    std::fill_n(layer().template var<LTS::ZeroFaceTrace>(Cfg()), Solver::FaceTraceSize, real{0});
    setFaces();
    storage_.synchronizeTo(OnDevice, api().getDefaultStream());
    api().syncDefaultStreamWithHost();
  }

  /// How many of the faces are under gravity.
  [[nodiscard]] std::size_t surfaces() const { return faces_.size(); }

  /// The step on the host.
  [[nodiscard]] Result runOnHost() {
    Result result{displacements_, std::vector<Field>(Count)};
    GravitationalFreeSurfaceBc<Cfg> condition(Gravity);
    kernel::fsgKernel<Cfg> mover{};
    mover.bindGlobals(seissol::Pool<Cfg>::host());
    kernel::fsgFlux<Cfg> flux{};
    flux.bindGlobals(seissol::Pool<Cfg>::host());
    alignas(Alignment) const FaceTraceT<Cfg> zero{};
    for (std::size_t cell = 0; cell < Count; ++cell) {
      real* update = result.updates[cell].values.data();
      CellMaterialData material{};
      material.local = &materials_[cell];
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        FaceTraceT<Cfg> trace{};
        writeFaceTrace<Cfg>(states_.integrals[cell].values.data(), face, trace.data());
        applyFaceCorrector<Cfg>(trace.data(), zero.data(), localIntegration()[cell], face, update);
        if (!underGravity(cell, face)) {
          continue;
        }
        const auto slot = boundarySlots()[cell][face];
        // (where the kernels of the host take them)
        alignas(Alignment) Displacement displacement = displacements_[surfaceSlotOf(slot)];
        alignas(Alignment) std::array<real, tensor::averageNormalDisplacement<Cfg>::size()>
            integral{};
        condition.evaluate(static_cast<std::int8_t>(face),
                           mover,
                           faces_[slot],
                           displacement.data(),
                           integral.data(),
                           states_.derivatives[cell].values.data(),
                           nullptr,
                           TimeStepWidth,
                           material);
        result.displacements[surfaceSlotOf(slot)] = displacement;

        const real density = materials_[cell].getDensity();
        flux.g2m = -2 * Gravity;
        flux.rho = &density;
        flux.averageNormalDisplacement = integral.data();
        flux.AminusT = outside_[slot].values.data();
        bindLiftTarget(flux, update);
        flux.execute(face);
      }
    }
    return result;
  }

  /// The step on the device: the outputs of the cells, the surface, and the correctors.
  [[nodiscard]] Result runOnDevice() {
    using Id = recording::inner_keys::Wp::Id;
    using Face = GravitationalFreeSurfaceFace<Cfg>;
    const recording::CorrectionForm form{};
    // (nobody reads the integrals of a neighbor)
    const recording::IntegralExchange integralExchange;
    initializer::sizeWavePropagationScratchpads(storage_, form);
    storage_.allocateScratchPads(initializer::ScratchpadSharing::PerLayer);

    Result result{displacements_, std::vector<Field>(Count)};
    auto* faces = static_cast<Face*>(api().allocGlobMem(faces_.size() * sizeof(Face)));
    auto* displacements = static_cast<Displacement*>(
        api().allocGlobMem(displacements_.size() * sizeof(Displacement)));
    copyToDevice(displacements, displacements_.data(), displacements_.size());
    BoundaryFacesOfLayer<Cfg> hostFaces{};
    hostFaces.gravity = faces_.data();
    BoundaryFacesOfLayer<Cfg> deviceFaces{};
    deviceFaces.gravity = faces;
    deviceFaces.displacements =
        reinterpret_cast<real(*)[tensor::faceDisplacement<Cfg>::size()]>(displacements);
    recording::LocalIntegrationRecorder<Cfg>(Gravity, hostFaces, deviceFaces, integralExchange)
        .record(layer());
    recording::NeighIntegrationRecorder<Cfg>(deviceFaces, form, integralExchange).record(layer());
    // with the constants of the faces, which the recorder sets; the step has to write the whole
    // trace, so it is not zero before
    for (auto& face : faces_) {
      std::fill(std::begin(face.pressureTrace), std::end(face.pressureTrace), real{17});
    }
    copyToDevice(faces, faces_.data(), faces_.size());

    // what the predictor leaves
    auto* integrals =
        static_cast<real*>(layer().template var<LTS::IntegratedDofsScratch>(Cfg(), OnDevice));
    auto* derivatives =
        static_cast<real*>(layer().template var<LTS::DerivativesScratch>(Cfg(), OnDevice));
    for (std::size_t cell = 0; cell < Count; ++cell) {
      copyToDevice(integrals + cell * Solver::IntegralsSize,
                   states_.integrals[cell].values.data(),
                   Solver::IntegralsSize);
    }
    // (not every cell has a place for its derivatives)
    for (const auto cell : recording::predictorCells<Cfg>(layer(), integralExchange).writing) {
      copyToDevice(derivatives, states_.derivatives[cell].values.data(), Solver::DerivativesSize);
      derivatives += Solver::DerivativesSize;
    }

    memory::ManagedAllocator allocator;
    auto onHost = seissol::Pool<Cfg>::host();
    GlobalData<Cfg> onDevice{};
    initializer::GlobalDataInitializerOnDevice::init<Cfg>(
        onDevice, allocator, memory::Memkind::DeviceGlobalMemory);
    kernels::FaceOutputs<Cfg> outputs;
    outputs.setGlobalData(onDevice);
    kernels::LocalBoundary<Cfg> boundary;
    boundary.setGlobalData(CompoundGlobalData<Cfg>{.onHost = &onHost, .onDevice = &onDevice});
    kernels::BatchedFaceCorrectors<Cfg> correctors{};
    correctors.bindGlobals(onDevice);

    auto& table = layer().getConditionalTable();
    parallel::runtime::StreamRuntime runtime;
    real* fields = recording::liftedFieldOf<Cfg>(layer(), 0);
    std::vector<real> updates(Count * FieldSize);
    copyToDevice(fields, updates.data(), updates.size());
    outputs.writeBatched(table, true, kernels::Substeps<Cfg>{}, runtime);
    boundary.moveSurfaceBatched(table, TimeStepWidth, runtime);
    kernels::applyFaceCorrectorsBatched<Cfg>(
        correctors, table, 0, runtime, [](auto& krnl, auto& batch) {
          const auto& targets = batch.template get<real*>(Id::FluxTarget)->getBatchData();
          if constexpr (requires { krnl.Qext; }) {
            SEISSOL_BIND_BATCH(krnl, Qext, targets, 0);
          } else {
            SEISSOL_BIND_BATCH(krnl, Q, targets, 0);
          }
        });
    runtime.wait();

    api().copyFrom(updates.data(), fields, updates.size() * sizeof(real));
    for (std::size_t cell = 0; cell < Count; ++cell) {
      std::copy_n(&updates[cell * FieldSize], FieldSize, result.updates[cell].values.begin());
    }
    api().copyFrom(
        result.displacements.data(), displacements, displacements_.size() * sizeof(Displacement));
    api().freeGlobMem(faces);
    api().freeGlobMem(displacements);
    return result;
  }

  private:
  static constexpr auto OnDevice = initializer::AllocationPlace::Device;

  /// The values are there once this returns, for the kernels on any stream.
  template <typename T>
  static void copyToDevice(T* target, const T* source, std::size_t count) {
    memory::memcopyTyped(
        target, source, count, memory::Memkind::DeviceGlobalMemory, memory::Memkind::Standard);
  }

  static auto& api() { return ::device::DeviceInstance::instance().api(); }

  LTS::Layer& layer() {
    return storage_.layer(
        initializer::LayerIdentifier(HaloType::Interior, configIdOf<Cfg>(), std::size_t{0}));
  }

  auto* localIntegration() { return layer().template var<LTS::LocalIntegration>(Cfg()); }
  auto* boundarySlots() { return layer().template var<LTS::BoundarySlots>(); }

  /// No face of the first cell, all of the second one, and some of each of the others.
  static bool underGravity(std::size_t cell, std::size_t face) {
    return cell == 1 || (cell != 0 && (cell + face) % 3 != 0);
  }

  /// The place of the displacement of a face of the boundary condition: among the faces of the
  /// surface, which are in another order.
  [[nodiscard]] std::size_t surfaceSlotOf(std::size_t slot) const {
    return displacements_.size() - 1 - slot;
  }

  void setFaces() {
    // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
    std::mt19937 rng(20270107);
    std::uniform_real_distribution<double> positive(0.4, 2.5);
    std::normal_distribution<double> gauss(0.0, 1.0);

    for (std::size_t index = 0; index < Count * Cell::NumFaces; ++index) {
      if (underGravity(index / Cell::NumFaces, index % Cell::NumFaces)) {
        Displacement displacement{};
        init::faceDisplacement<Cfg>::view::create(displacement.data())
            .forall([&](const auto* entry, real& value) {
              // (the rows behind the nodes hold zeros)
              constexpr auto Nodes = tensor::faceDisplacement<Cfg>::Shape[multisim::BasisDim<Cfg>];
              value = entry[multisim::BasisDim<Cfg>] < Nodes ? static_cast<real>(gauss(rng)) : 0;
            });
        displacements_.push_back(displacement);
      }
    }
    faces_.resize(displacements_.size());
    outside_.resize(displacements_.size());

    auto* cellInformation = layer().template var<LTS::CellInformation>();
    auto* material = layer().template var<LTS::Material>();
    auto* surfaceSlots = layer().template var<LTS::SurfaceSlots>();
    auto* faceTraces = layer().template var<LTS::FaceTracesDevice>(Cfg());
    auto* bucket = static_cast<real*>(layer().template var<LTS::Buffers>(Cfg(), OnDevice));
    std::uint32_t slot = 0;
    for (std::size_t cell = 0; cell < Count; ++cell) {
      // (in a run, these cells are fluids, and lambda alone gives their impedance; solids have more
      // entries in the operators to compare, but a strong attenuation may make lambda negative)
      auto drawn = coefficients::configuredMaterial<Material>(rng);
      while (drawn.getLambdaBar() <= 0) {
        drawn = coefficients::configuredMaterial<Material>(rng);
      }
      materials_.push_back(drawn);
    }
    for (std::size_t cell = 0; cell < Count; ++cell) {
      material[cell].local = &materials_[cell];
      auto& information = cellInformation[cell];
      information.weightAdjusted = AlwaysWeightAdjusted<Cfg>;
      // (faces without a neighbor have no buffer)
      information.ltsSetup = LtsSetup();
      std::array<CoordinateT, Cell::NumFaces> normals{};
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        const bool gravity = underGravity(cell, face);
        const auto type = gravity ? FaceType::FreeSurfaceGravity : FaceType::FreeSurface;
        information.faceTypes[face] = type;
        faceTraces[cell][face] = bucket + (cell * Cell::NumFaces + face) * Solver::FaceTraceSize;
        boundarySlots()[cell][face] = LTS::NoBoundarySlot;
        surfaceSlots[cell][face] = LTS::NoSurfaceSlot;

        const auto operators = facecorrectortest::formOperators<Cfg>(
            rng, materials_[cell], materials_[cell], type, -0.37 * positive(rng));
        normals[face] = operators.normal;
        std::copy(
            operators.own.begin(), operators.own.end(), localIntegration()[cell].nApNm1[face]);
        if (gravity) {
          boundarySlots()[cell][face] = slot;
          surfaceSlots[cell][face] = surfaceSlotOf(slot);
          std::copy(operators.matT.begin(), operators.matT.end(), faces_[slot].dataT);
          std::copy(operators.matTinv.begin(), operators.matTinv.end(), faces_[slot].dataTinv);
          std::copy(
              operators.outside.begin(), operators.outside.end(), outside_[slot].values.begin());
          ++slot;
        }
      }
      if constexpr (FactoredFlux<Cfg>) {
        information.factoredFlux =
            initializer::FluxNumbers<Cfg>::set(normals, materials_[cell], localIntegration()[cell]);
      }
    }
  }

  LTS::Storage storage_;
  // what the predictor leaves of the cells, and their materials
  faceoutputstest::Layer<Cfg> states_;
  std::vector<Material> materials_;
  // per face under gravity: its data, the operator of the state outside of it, and, in the order of
  // the surface, its displacement
  std::vector<GravitationalFreeSurfaceFace<Cfg>> faces_;
  std::vector<faceoutputstest::Field<real, tensor::AminusT<Cfg>::size()>> outside_;
  std::vector<Displacement> displacements_;
};

template <typename Cfg>
void compareWithHost() {
  using Cells = CellsAtSurface<Cfg>;
  using Lifted = weightadjusted::Lifted<Cfg>;
  Cells cells;
  REQUIRE(cells.surfaces() > 0);
  auto expected = cells.runOnHost();
  auto result = cells.runOnDevice();
  for (std::size_t slot = 0; slot < cells.surfaces(); ++slot) {
    CAPTURE(slot);
    faceoutputstest::checkTensor<Real<Cfg>>(
        "displacement",
        init::faceDisplacement<Cfg>::view::create(result.displacements[slot].data()),
        init::faceDisplacement<Cfg>::view::create(expected.displacements[slot].data()));
  }
  constexpr std::size_t Written = tensor::AplusT<Cfg>::Shape[1];
  for (std::size_t cell = 0; cell < Cells::Count; ++cell) {
    CAPTURE(cell);
    const auto fieldOf = [](auto& update) {
      return facecorrectortest::fieldOf<Cfg>(
          Lifted::Init::view::create(update.values.data()), 0, Written);
    };
    facecorrectortest::requireUpdate<Cfg>(fieldOf(result.updates[cell]),
                                          fieldOf(expected.updates[cell]));
  }
}

} // namespace surfacetracetest

TEST_CASE("A surface with gravity hands its cells a pressure on a device" *
          doctest::test_suite("kernel")) {
  const auto& device = ::device::DeviceInstance::instance();
  device.api().setDevice(0);
  device.api().initialize();
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    CAPTURE(configName(configValue(configIdOf<Cfg>())));
    if constexpr (SurfaceHandsPressure<Cfg>) {
      surfacetracetest::compareWithHost<Cfg>();
    }
  });
}

} // namespace seissol::unit_test

#endif // ACL_DEVICE

#endif // SEISSOL_TESTS_WAVEPROPAGATION_SOLVER_SURFACETRACE_T_H_
