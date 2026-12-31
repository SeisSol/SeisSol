// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FLUXNUMBERS_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FLUXNUMBERS_T_H_

// The numbers of the waves at the faces of a cell, which a kernel of a device can take the flux of
// the faces from in the place of a matrix per face (FactoredFlux; kernels/waveflux.py in the
// generator). The setup reads them off the matrices and has to notice where they do not make these
// up (initializer::FluxNumbers). Checked here with the operators of the faces that the setup knows,
// with the impedances the numbers come from, and on a device with the kernel for the matrices.

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "FaceCorrector.t.h"
#include "FaceTraces.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "InterfaceFaces.h"
#include "MaterialBuilders.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/CellFlux.h"
#include "WavePropagation/Setup/FluxNumbers.h"
#include "WavePropagation/Solver/CellData.h"
#include "WeightApplication.h"

#ifdef ACL_DEVICE
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Memory/Batch/BatchData.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/GlobalData.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "WavePropagation/Solver/FaceTraces.h"

#include <Device/device.h>
#endif

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <random>
#include <type_traits>
#include <vector>

namespace seissol::unit_test {

namespace fluxnumberstest {

template <typename Cfg>
struct HasFluxNumbers : std::bool_constant<FactoredFlux<Cfg>> {};

/// The conditions at a face whose flux is made of the waves that run from there into the cell.
constexpr FaceType WaveFaceTypes[] = {
    FaceType::Regular, FaceType::FreeSurface, FaceType::Outflow, FaceType::FreeSurfaceGravity};

/// Forms the operator of a face that lies askew as the setup does (CellLocalMatrices.cpp), of a
/// cell of the material `local` towards `neighbor` or a boundary, in `target`; the normal of the
/// face.
template <typename Cfg>
CoordinateT formOperator(std::mt19937& rng,
                         const model::MaterialOf<Cfg>& local,
                         const model::MaterialOf<Cfg>& neighbor,
                         FaceType faceType,
                         double fluxScale,
                         Real<Cfg>* target) {
  using real = Real<Cfg>;
  // (the operators of a cell need not start where the kernels take them)
  alignas(Alignment) std::array<real, tensor::AplusT<Cfg>::size()> aplus{};
  alignas(Alignment) std::array<real, tensor::T<Cfg>::size()> matT{};
  alignas(Alignment) std::array<real, tensor::Tinv<Cfg>::size()> matTinv{};
  const auto frame = facecorrectortest::randomRotation<Cfg>(rng, matT.data(), matTinv.data());

  alignas(Alignment) std::array<real, tensor::QgodLocal<Cfg>::size()> godLocal{};
  alignas(Alignment) std::array<real, tensor::QgodNeighbor<Cfg>::size()> godNeighbor{};
  auto viewGodLocal = init::QgodLocal<Cfg>::view::create(godLocal.data());
  auto viewGodNeighbor = init::QgodNeighbor<Cfg>::view::create(godNeighbor.data());
  seissol::model::getTransposedGodunovState(
      frame.turned(local), frame.turned(neighbor), faceType, viewGodLocal, viewGodNeighbor);
  takeOwnTraceOff<Cfg>(viewGodLocal);
  alignas(Alignment) std::array<real, tensor::star<Cfg>::size(0)> star{};
  auto viewStar = init::star<Cfg>::template view<0>::create(star.data());
  initializer::liftedCoefficientMatrix<Cfg>(
      frame.turned(local), AlwaysWeightAdjusted<Cfg>, viewStar);

  alignas(Alignment) std::array<real, tensor::QcorrLocal<Cfg>::size()> qcorrLocal{};
  kernel::computeFluxSolverLocal<Cfg> localSolver{};
  localSolver.fluxScale = fluxScale;
  localSolver.AplusT = aplus.data();
  localSolver.QgodLocal = godLocal.data();
  localSolver.QcorrLocal = qcorrLocal.data();
  localSolver.T = matT.data();
  localSolver.Tinv = matTinv.data();
  localSolver.star(0) = star.data();
  localSolver.execute();

  if (faceType == FaceType::FreeSurfaceGravity || faceType == FaceType::Dirichlet) {
    // the ghost state of the condition is a map of the state of the cell, in the coordinates of the
    // face
    alignas(Alignment) std::array<real, tensor::Tinv<Cfg>::size()> identityTinv{};
    const auto identity =
        init::identityT<Cfg>::view::create(const_cast<real*>(init::identityT<Cfg>::Values));
    init::Tinv<Cfg>::view::create(identityTinv.data()).forall([&](const auto* entry, real& value) {
      value = identity.isInRange(entry[0], entry[1]) ? identity(entry[0], entry[1]) : 0;
    });
    alignas(Alignment) std::array<real, tensor::AminusT<Cfg>::size()> aminus{};
    alignas(Alignment) std::array<real, tensor::QcorrNeighbor<Cfg>::size()> qcorrNeighbor{};
    kernel::computeFluxSolverNeighbor<Cfg> neighborSolver{};
    neighborSolver.fluxScale = fluxScale;
    neighborSolver.AminusT = aminus.data();
    neighborSolver.QgodNeighbor = godNeighbor.data();
    neighborSolver.QcorrNeighbor = qcorrNeighbor.data();
    neighborSolver.T = matT.data();
    neighborSolver.Tinv = identityTinv.data();
    neighborSolver.star(0) = star.data();
    neighborSolver.execute();

    if (faceType == FaceType::FreeSurfaceGravity) {
      kernel::foldFreeSurfaceGravity<Cfg> foldSolver{};
      foldSolver.bindGlobals(seissol::Pool<Cfg>::host());
      foldSolver.AplusT = aplus.data();
      foldSolver.AminusT = aminus.data();
      foldSolver.Tinv = matTinv.data();
      foldSolver.execute();
    } else {
      std::normal_distribution<double> gauss(0.0, 1.0);
      alignas(Alignment) std::array<real, tensor::dirichletMap<Cfg>::size()> dirichletMap{};
      for (auto& value : dirichletMap) {
        value = static_cast<real>(gauss(rng));
      }
      kernel::foldDirichlet<Cfg> foldSolver{};
      foldSolver.AplusT = aplus.data();
      foldSolver.AminusT = aminus.data();
      foldSolver.Tinv = matTinv.data();
      foldSolver.dirichletMap = dirichletMap.data();
      foldSolver.execute();
    }
  }
  std::copy(aplus.begin(), aplus.end(), target);
  return frame.normal();
}

/// The impedances of a material for its pressure and its shear waves.
template <typename MaterialT>
std::array<double, 2> impedancesOf(const MaterialT& material) {
  const auto density = material.getDensity();
  return {std::sqrt(density * (material.getLambdaBar() + 2 * material.getMuBar())),
          std::sqrt(density * material.getMuBar())};
}

/// A cell with the operators of its faces, each with another condition.
template <typename Cfg>
struct TestCell {
  using Material = model::MaterialOf<Cfg>;
  Material material;
  std::array<CoordinateT, Cell::NumFaces> normals{};
  std::array<FaceType, Cell::NumFaces> faceTypes{};
  std::array<double, Cell::NumFaces> fluxScales{};
  std::array<Material, Cell::NumFaces> neighbors{};

  /// A random one, in an elastic solid or, if so asked, in a medium without shear waves, with the
  /// condition number `first` of the list above on its first face.
  TestCell(std::mt19937& rng, bool withoutShear, std::size_t first, LocalIntegrationData<Cfg>& data)
      : material(coefficients::configuredMaterial<Material>(rng, withoutShear)) {
    std::uniform_real_distribution<double> positive(0.4, 2.5);
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      faceTypes[face] = WaveFaceTypes[(first + face) % std::size(WaveFaceTypes)];
      // every other one of the neighbors without shear waves
      neighbors[face] =
          faceTypes[face] == FaceType::Regular
              ? coefficients::configuredMaterial<Material>(rng, first % (2 * Cell::NumFaces) >= 4)
              : material;
      fluxScales[face] = -0.37 * positive(rng);
      normals[face] = formOperator<Cfg>(
          rng, material, neighbors[face], faceTypes[face], fluxScales[face], data.nApNm1[face]);
    }
  }
};

/// The numbers of a cell make up the operators of all of its faces, and come from the impedances on
/// both sides of a face.
template <typename Cfg>
void checkNumbers() {
  using Numbers = initializer::FluxNumbers<Cfg>;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261230);
  // (without shear waves, nothing but the rounding, which is another one on every face, tells two
  // of the numbers)
  constexpr std::size_t WithShear = 24;
  constexpr std::size_t WithoutShear = 200;
  for (std::size_t sample = 0; sample < WithShear + WithoutShear; ++sample) {
    CAPTURE(sample);
    const bool withoutShear = sample >= WithShear;
    LocalIntegrationData<Cfg> data{};
    const TestCell<Cfg> cell(rng, withoutShear, sample, data);
    REQUIRE(Numbers::set(cell.normals, cell.material, data));

    constexpr double Tolerance = 10 * godunovTolerance<Cfg>();
    const auto [pressure, shear] = impedancesOf(cell.material);
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      CAPTURE(face);
      const auto type = cell.faceTypes[face];
      auto [pressureOutside, shearOutside] = impedancesOf(cell.neighbors[face]);
      if (type == FaceType::FreeSurface || type == FaceType::FreeSurfaceGravity) {
        pressureOutside = shearOutside = 0;
      }
      const auto* numbers = data.faceFluxNumbers[face];
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        CHECK(numbers[d] == static_cast<Real<Cfg>>(cell.normals[face][d]));
      }
      const auto scale = cell.fluxScales[face];
      const auto alongTraction = scale / (pressure + pressureOutside);
      const auto alongVelocity = pressureOutside * alongTraction;
      const auto check = [&](double value, double expected, double size) {
        CHECK(value == doctest::Approx(expected).epsilon(Tolerance).scale(std::abs(size)));
      };
      // the waves along the normal
      check(numbers[5], alongTraction, alongTraction);
      check(numbers[6], alongVelocity, scale);
      if (withoutShear) {
        // the others do nothing, and must not be large
        CHECK(std::abs(numbers[3]) <= (1 + Tolerance) * std::abs(alongTraction));
        CHECK(std::abs(numbers[4]) <= (1 + Tolerance) * std::abs(scale));
      } else {
        // (the surface with gravity leaves the shear stresses as they are)
        const auto acrossTraction = scale / (shear + shearOutside);
        const auto acts = type == FaceType::FreeSurfaceGravity ? 0.0 : 1.0;
        check(numbers[3], acts * acrossTraction, acrossTraction);
        check(numbers[4], shearOutside * acrossTraction, scale);
      }
    }
  }
}

/// Fluxes that are not made of the waves alone are noticed, on whichever face they are.
template <typename Cfg>
void checkOtherFluxes() {
  using real = Real<Cfg>;
  using Numbers = initializer::FluxNumbers<Cfg>;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261231);
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    CAPTURE(face);
    LocalIntegrationData<Cfg> data{};
    TestCell<Cfg> cell(rng, false, face, data);
    REQUIRE(Numbers::set(cell.normals, cell.material, data));

    // a Rusanov flux damps every quantity at the same speed
    std::array<real, tensor::AplusT<Cfg>::size()> aplus{};
    std::copy_n(data.nApNm1[face], aplus.size(), aplus.begin());
    auto view = init::AplusT<Cfg>::view::create(data.nApNm1[face]);
    const auto speed = cell.fluxScales[face] * cell.material.getMaxWaveSpeed();
    for (std::size_t quantity = 0; quantity < Numbers::Quantities; ++quantity) {
      view(quantity, quantity) += static_cast<real>(0.1 * speed);
    }
    CHECK_FALSE(Numbers::set(cell.normals, cell.material, data));
    std::copy(aplus.begin(), aplus.end(), data.nApNm1[face]);
    CHECK(Numbers::set(cell.normals, cell.material, data));

    // a condition that makes the ghost state of all quantities of the cell
    cell.normals[face] = formOperator<Cfg>(rng,
                                           cell.material,
                                           cell.material,
                                           FaceType::Dirichlet,
                                           cell.fluxScales[face],
                                           data.nApNm1[face]);
    CHECK_FALSE(Numbers::set(cell.normals, cell.material, data));
  }
}

#ifdef ACL_DEVICE
/// The kernel of the device with the numbers and the one with the matrices, on the cells of a
/// layer.
template <typename Cfg>
void compareOnDevice() {
  using namespace seissol::recording;
  using real = Real<Cfg>;
  using Lifted = weightadjusted::Lifted<Cfg>;
  using Id = inner_keys::Wp::Id;
  constexpr std::size_t Cells = 7;
  constexpr std::size_t TraceSize = tensor::faceTrace<Cfg>::size();
  constexpr std::size_t TargetSize = Lifted::Tensor::size();
  const auto& device = ::device::DeviceInstance::instance();

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20270101);
  std::vector<LocalIntegrationData<Cfg>> data(Cells);
  for (std::size_t i = 0; i < Cells; ++i) {
    const TestCell<Cfg> cell(rng, i == 3, i, data[i]);
    REQUIRE(initializer::FluxNumbers<Cfg>::set(cell.normals, cell.material, data[i]));
  }

  // stresses are larger than velocities by about an impedance
  std::normal_distribution<double> gauss(0.0, 1.0);
  const auto random = [&](std::size_t arrays, std::size_t size) {
    std::vector<real> values(arrays * size);
    std::generate(values.begin(), values.end(), [&] { return static_cast<real>(gauss(rng)); });
    return values;
  };
  const auto traces = random(2 * Cell::NumFaces * Cells, TraceSize);
  const auto before = random(Cells, TargetSize);

  std::vector<void*> memory;
  const auto upload = [&](const auto& values) {
    using T = std::decay_t<decltype(values)>::value_type;
    auto* target = static_cast<T*>(device.api().allocGlobMem(values.size() * sizeof(T)));
    memory.push_back(target);
    memory::memcopyTyped(target,
                         values.data(),
                         values.size(),
                         memory::Memkind::DeviceGlobalMemory,
                         memory::Memkind::Standard);
    return target;
  };
  const auto addresses = [](auto* first, std::size_t count, std::size_t distance) {
    std::vector<real*> result(count);
    for (std::size_t i = 0; i < count; ++i) {
      result[i] = reinterpret_cast<real*>(first + i * distance);
    }
    return result;
  };
  auto* deviceTraces = upload(traces);
  auto* deviceData = upload(data);

  memory::ManagedAllocator allocator;
  GlobalData<Cfg> globalData{};
  initializer::GlobalDataInitializerOnDevice::init<Cfg>(
      globalData, allocator, memory::Memkind::DeviceGlobalMemory);
  kernels::BatchedFaceCorrectors<Cfg> prototypes{};
  prototypes.bindGlobals(globalData);

  const auto run = [&](const ConditionalKey& key) {
    auto* target = upload(before);
    ConditionalTable table;
    auto& entry = table[key];
    constexpr auto Traces = Cell::NumFaces * Cells;
    const auto own = addresses(deviceTraces, Traces, TraceSize);
    const auto across = addresses(deviceTraces + Traces * TraceSize, Traces, TraceSize);
    const auto targets = addresses(target, Cells, TargetSize);
    const auto operators = addresses(deviceData, Cells, 1);
    entry.set(Id::FaceTrace, own);
    entry.set(Id::FaceTraceNeighbor, across);
    entry.set(Id::FluxTarget, targets);
    entry.set(Id::LocalIntegrationData, operators);
    std::vector<unsigned> cells(Cells);
    std::iota(cells.begin(), cells.end(), 0);
    entry.set(inner_keys::Indices::Id::Cells, cells);
    parallel::runtime::StreamRuntime runtime;
    kernels::applyFaceCorrectorsBatched<Cfg>(
        prototypes, table, 0, runtime, [](auto& krnl, auto& batch) {
          const auto fields = batch.template get<real*>(Id::FluxTarget)->getBatchData();
          if constexpr (requires { krnl.Qext; }) {
            SEISSOL_BIND_BATCH(krnl, Qext, fields, 0);
          } else {
            SEISSOL_BIND_BATCH(krnl, Q, fields, 0);
          }
        });
    runtime.wait();
    std::vector<real> after(before.size());
    device.api().copyFrom(after.data(), target, after.size() * sizeof(real));
    return after;
  };
  auto expected = run(ConditionalKey(*KernelNames::FaceCorrector, *ComputationKind::None));
  auto result = run(ConditionalKey(KernelNames::FaceCorrector || KernelNames::FluxNumbers));

  constexpr std::size_t Written = tensor::AplusT<Cfg>::Shape[1];
  auto start = before;
  for (std::size_t cell = 0; cell < Cells; ++cell) {
    for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
      const auto field = [&](auto& values) {
        return facecorrectortest::fieldOf<Cfg>(
            Lifted::Init::view::create(&values[cell * TargetSize]), simulation, Written);
      };
      const auto first = field(start);
      const auto matrices = field(expected);
      const auto numbers = field(result);
      // the stresses, the velocities and the memory variables, each of one unit
      constexpr std::array<Eigen::Index, 4> Parts{0, 6, 6 + Cell::Dim, Written};
      for (std::size_t part = 0; part + 1 < Parts.size(); ++part) {
        const auto count = Parts[part + 1] - Parts[part];
        if (count > 0) {
          CAPTURE(cell);
          CAPTURE(part);
          const auto largest = [&](const auto& values) -> double {
            return values.middleCols(Parts[part], count).cwiseAbs().maxCoeff();
          };
          const auto change = largest(matrices - first);
          REQUIRE(change > 0);
          CHECK(largest(numbers - matrices) <=
                godunovTolerance<Cfg>() * std::max(change, largest(matrices)));
        }
      }
    }
  }

  for (auto* pointer : memory) {
    device.api().freeGlobMem(pointer);
  }
}
#endif

} // namespace fluxnumberstest

TEST_CASE_TEMPLATE_DEFINE("The numbers of the waves at the faces of a cell make up its flux" *
                              doctest::test_suite("model"),
                          Cfg,
                          FluxNumbersOfFaces) {
  fluxnumberstest::checkNumbers<Cfg>();
}
TEST_CASE_TEMPLATE_APPLY(FluxNumbersOfFaces, ConfigsWhere<fluxnumberstest::HasFluxNumbers>);

TEST_CASE_TEMPLATE_DEFINE("A cell with a flux that is not made of its waves keeps the matrices" *
                              doctest::test_suite("model"),
                          Cfg,
                          FluxNumbersOtherFluxes) {
  fluxnumberstest::checkOtherFluxes<Cfg>();
}
TEST_CASE_TEMPLATE_APPLY(FluxNumbersOtherFluxes, ConfigsWhere<fluxnumberstest::HasFluxNumbers>);

#ifdef ACL_DEVICE
TEST_CASE("On GPUs the numbers of the waves at the faces make the flux of the matrices" *
          doctest::test_suite("model")) {
  const auto& device = ::device::DeviceInstance::instance();
  device.api().setDevice(0);
  device.api().initialize();
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (FactoredFlux<Cfg>) {
      CAPTURE(configName(configValue(configIdOf<Cfg>())));
      fluxnumberstest::compareOnDevice<Cfg>();
    }
  });
  // as in main(); otherwise, the device is torn down only by static destructors at exit
  device.api().finalize();
}
#endif

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FLUXNUMBERS_T_H_
