// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Quadrature.h"
#include "GeneratedCode/configboundary.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/FaceTraces.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Solver/ConfigBoundary.h"

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/GlobalData.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Parallel/Runtime/Stream.h"

#include <Device/device.h>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace seissol::unit_test {

namespace configboundarytest {

/// Whether the configuration `Cfg` is a damaged solid, whose canonical form is all that its cells
/// transport.
template <typename Cfg>
constexpr bool DamagedConfig =
    kernels::FamilyOf<Cfg> == model::familyIndex<model::DamageMaterial>();

/// The length of the interval of the cell that the traces integrate over, which the background
/// stress of a damaged solid enters with.
constexpr double Interval = 0.75;

template <typename Cfg>
constexpr std::size_t Modes = tensor::faceTrace<Cfg>::Shape[multisim::BasisDim<Cfg>];
template <typename Cfg>
constexpr std::size_t Quantities = tensor::faceTrace<Cfg>::Shape[multisim::BasisDim<Cfg> + 1];

/// Fills `trace`, a face trace of the configuration `Cfg`, with distinct values of order one.
template <typename Cfg>
void fillTrace(Real<Cfg>* trace) {
  auto view = init::faceTrace<Cfg>::view::create(trace);
  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    for (std::size_t mode = 0; mode < Modes<Cfg>; ++mode) {
      for (std::size_t quantity = 0; quantity < Quantities<Cfg>; ++quantity) {
        // not too smooth in the mode index
        multisim::multisimWrap<Cfg>(view, sim, mode, quantity) = static_cast<Real<Cfg>>(
            std::sin(1.0 + 0.7 * static_cast<double>(mode) + 1.3 * static_cast<double>(quantity) +
                     2.1 * static_cast<double>(sim)));
      }
    }
  }
}

/// Whether the conversion takes the coupling matrix of the face: towards a neighbor of another
/// family, unless the face has a corrector of its own (kernels::CoupledCorrectors).
template <typename Cfg, typename NeighborCfg>
constexpr bool TakesCoupling =
    kernels::CoupledConvertible<Cfg, NeighborCfg> && !kernels::CoupledCorrectors<Cfg>;

/// The size of the coupling matrix of a face between a cell of the configuration `Cfg` and a
/// neighbor of `NeighborCfg`, at least one.
template <typename Cfg, typename NeighborCfg>
constexpr std::size_t couplingSize() {
  if constexpr (TakesCoupling<Cfg, NeighborCfg>) {
    return tensor::coupling<Cfg>::size(kernels::FamilyOf<NeighborCfg>);
  } else {
    return 1;
  }
}

/// What the trace of a neighbor of the configuration `NeighborCfg` converts into for a cell of the
/// configuration `Cfg`: a face trace of the cell, or for the corrector of a companion the face
/// trace in the quantities of the family of the neighbor (coupledTrace).
template <typename Cfg, typename NeighborCfg>
struct ConvertedTrace {
  static constexpr bool OfNeighbor =
      kernels::CoupledConvertible<Cfg, NeighborCfg> && kernels::CoupledCorrectors<Cfg>;

  static constexpr std::size_t size() {
    if constexpr (OfNeighbor) {
      return tensor::coupledTrace<Cfg>::size(kernels::FamilyOf<NeighborCfg>);
    } else {
      return tensor::faceTrace<Cfg>::size();
    }
  }

  static constexpr std::size_t quantities() {
    if constexpr (OfNeighbor) {
      return tensor::coupledTrace<Cfg>::Shape[kernels::FamilyOf<NeighborCfg>]
                                             [multisim::BasisDim<Cfg> + 1];
    } else {
      return Quantities<Cfg>;
    }
  }

  static auto view(Real<Cfg>* trace) {
    if constexpr (OfNeighbor) {
      return init::coupledTrace<Cfg>::template view<kernels::FamilyOf<NeighborCfg>>::create(trace);
    } else {
      return init::faceTrace<Cfg>::view::create(trace);
    }
  }
};

/// The quantity that the row `row` of a coupling matrix (tensor::coupling) reads of what a neighbor
/// of the configuration `NeighborCfg` transports: those of its Riemann problem, which come first,
/// or of a damaged solid the stress and the velocity.
template <typename NeighborCfg>
std::size_t readOfNeighbor(std::size_t row) {
  if constexpr (DamagedConfig<NeighborCfg>) {
    using Material = model::MaterialOf<NeighborCfg>;
    constexpr std::size_t Stress = 6;
    return row < Stress
               ? model::roleOffset(Material::TransportGroups, model::FaceRole::Traction) + row
               : model::roleOffset(Material::TransportGroups, model::FaceRole::Velocity) + row -
                     Stress;
  } else {
    return row;
  }
}

/// What the converted trace of a neighbor is made of, a row per quantity of ConvertedTrace: the
/// coefficients of the quantities of the neighbor (`map`), and a constant (`constant`).
struct Expected {
  std::vector<std::vector<double>> map;
  std::vector<double> constant;
};

/// What the trace of a neighbor of the configuration `NeighborCfg` converts into: of the same
/// family, the quantities of the same names, all of them between two damaged solids; of the coupled
/// family, what the coupling matrix of the face makes of them, which this writes to `coupling` with
/// distinct entries of order one, and next to a damaged solid the last row of that matrix times the
/// interval, for its background stress; or for a corrector of its own the quantities of the
/// canonical form of the neighbor as they are.
template <typename Cfg, typename NeighborCfg>
Expected expectedConversion(Real<Cfg>* coupling) {
  constexpr auto Count = ConvertedTrace<Cfg, NeighborCfg>::quantities();
  Expected expected{
      .map = std::vector<std::vector<double>>(Count, std::vector<double>(Quantities<NeighborCfg>)),
      .constant = std::vector<double>(Count)};
  auto& map = expected.map;
  if constexpr (ConvertedTrace<Cfg, NeighborCfg>::OfNeighbor) {
    constexpr auto Family = kernels::FamilyOf<NeighborCfg>;
    REQUIRE(map.size() ==
            generated::ConfigBoundaryKernels<Cfg>::CoupledCanonicalQuantities[Family]);
    for (std::size_t quantity = 0; quantity < map.size(); ++quantity) {
      map[quantity][quantity] = 1;
    }
  } else if constexpr (TakesCoupling<Cfg, NeighborCfg>) {
    constexpr auto Family = kernels::FamilyOf<NeighborCfg>;
    using NeighborQuantities = model::CoupledQuantitiesOf<model::MaterialOf<NeighborCfg>>;
    auto view = init::coupling<Cfg>::template view<Family>::create(coupling);
    // the quantities of the Riemann problem of the neighbor, in the quantities of the cell
    constexpr std::size_t Read = NeighborQuantities::NumQuantities;
    constexpr bool Background = generated::ConfigBoundaryKernels<Cfg>::CoupledBackground[Family];
    static_assert(Background == DamagedConfig<NeighborCfg>);
    REQUIRE(view.shape(0) == (Background ? Read + 1 : Read));
    REQUIRE(view.shape(1) == map.size());
    for (std::size_t row = 0; row < view.shape(0); ++row) {
      for (std::size_t quantity = 0; quantity < view.shape(1); ++quantity) {
        view(row, quantity) = static_cast<Real<Cfg>>(
            std::cos(0.3 + 0.9 * static_cast<double>(row) + 1.7 * static_cast<double>(quantity)));
        if (row < Read) {
          map[quantity][readOfNeighbor<NeighborCfg>(row)] = view(row, quantity);
        } else {
          expected.constant[quantity] = Interval * view(row, quantity);
        }
      }
    }
  } else if constexpr (DamagedConfig<Cfg>) {
    static_assert(Quantities<Cfg> == Quantities<NeighborCfg>);
    for (std::size_t quantity = 0; quantity < map.size(); ++quantity) {
      map[quantity][quantity] = 1;
    }
  } else {
    const auto& names = model::MaterialOf<Cfg>::Quantities;
    const auto& neighborNames = model::MaterialOf<NeighborCfg>::Quantities;
    // the names of a viscoelastic material leave out its memory variables
    const auto named = std::min(Quantities<Cfg>, names.size());
    for (std::size_t quantity = 0; quantity < named; ++quantity) {
      const auto same = static_cast<std::size_t>(
          std::distance(neighborNames.begin(),
                        std::find(neighborNames.begin(), neighborNames.end(), names[quantity])));
      if (same < neighborNames.size()) {
        map[quantity][same] = 1;
      }
    }
  }
  return expected;
}

/// Converts `trace`, what a neighbor of the configuration `NeighborCfg` wrote on the shared face,
/// into `converted` on the host, through `boundary`, with the coupling matrix `coupling` of the
/// shared face.
template <typename Cfg, typename NeighborCfg>
void convertOnHost(const kernels::ConfigBoundary<Cfg>& boundary,
                   Real<NeighborCfg>* trace,
                   Real<Cfg>* coupling,
                   Real<Cfg>* converted) {
  CellLocalInformation info{};
  info.faceTypes = {
      FaceType::Regular, FaceType::FreeSurface, FaceType::FreeSurface, FaceType::FreeSurface};
  info.neighborConfigIds = {configIdOf<NeighborCfg>(),
                            std::numeric_limits<std::uint32_t>::max(),
                            std::numeric_limits<std::uint32_t>::max(),
                            std::numeric_limits<std::uint32_t>::max()};
  info.ltsSetup.setNeighborBuffer(0, BufferType::StepIntegrals);
  info.ltsSetup.setNeighborGTSRelation(0, true);

  alignas(Alignment) std::array<Real<Cfg>, tensor::faceTrace<Cfg>::size()> zeroTrace{};
  const std::array<void*, Cell::NumFaces> faceNeighbors{trace, nullptr, nullptr, nullptr};
  const std::array<Real<Cfg>*, Cell::NumFaces> traceBuffers{converted, nullptr, nullptr, nullptr};
  std::array<const Real<Cfg>*, Cell::NumFaces> neighborTraces{};
  std::array<const Real<Cfg>*, Cell::NumFaces> coupledTraces{};
  const std::array<Real<Cfg>*, Cell::NumFaces> couplings{coupling, nullptr, nullptr, nullptr};
  boundary.computeNeighborTraces(info,
                                 couplings,
                                 faceNeighbors,
                                 zeroTrace.data(),
                                 traceBuffers,
                                 neighborTraces,
                                 coupledTraces);
  if constexpr (kernels::CoupledConvertible<Cfg, NeighborCfg> ||
                kernels::TakesCorrector<Cfg, NeighborCfg>) {
    // the corrector applies the converted trace apart, against zeros (see applyFaceCorrectors), or
    // the face has a corrector of its own
    REQUIRE(coupledTraces[0] == converted);
    REQUIRE(neighborTraces[0] == zeroTrace.data());
  } else {
    REQUIRE(neighborTraces[0] == converted);
    REQUIRE(coupledTraces[0] == nullptr);
  }
}

template <typename Cfg, typename NeighborCfg>
void checkConversion() {
  using RealT = Real<Cfg>;
  using NeighborReal = Real<NeighborCfg>;

  alignas(Alignment) std::array<RealT, couplingSize<Cfg, NeighborCfg>()> coupling{};
  const auto conversion = expectedConversion<Cfg, NeighborCfg>(coupling.data());

  // the precision of the less precise configuration
  const double tolerance =
      std::is_same_v<RealT, float> || std::is_same_v<NeighborReal, float> ? 1e-5 : 1e-12;

  kernels::ConfigBoundary<Cfg> boundary({configIdOf<Cfg>(), configIdOf<NeighborCfg>()});
  // over the interval of the cell, as the neighbor wrote it (no evaluation of its derivatives)
  boundary.setIntervals(Interval, 0.0, Interval);

  alignas(Alignment) std::array<NeighborReal, tensor::faceTrace<NeighborCfg>::size()> trace{};
  fillTrace<NeighborCfg>(trace.data());
  const auto neighborView = init::faceTrace<NeighborCfg>::view::create(trace.data());

  // the conversion writes all of it
  using ConvertedT = ConvertedTrace<Cfg, NeighborCfg>;
  static_assert(ConvertedT::size() <= kernels::neighborTraceSize<Cfg>());
  alignas(Alignment) std::array<RealT, ConvertedT::size()> buffer{};
  buffer.fill(std::numeric_limits<RealT>::quiet_NaN());
  convertOnHost<Cfg, NeighborCfg>(boundary, trace.data(), coupling.data(), buffer.data());
  if constexpr (TakesCoupling<Cfg, NeighborCfg>) {
    // the corrector takes the converted trace of a neighbor of another family as the cell's own
    // (see applyFaceCorrectors), so the conversion reflects it into the cell's parametrisation of
    // the face; reflected back, it is in the neighbor's, as the comparison below reads it
    const auto reflected = buffer;
    reflectFaceTrace<Cfg>(reflected.data(), buffer.data());
  }

  // the converted trace is the projection of the one of the neighbor onto the face basis of the
  // cell, in the sense of L2 (the polynomial of the neighbor itself where its degree is not above
  // the one of the cell): their difference is orthogonal to every function of the face basis of
  // the cell. That holds in every basis; in a hierarchical orthogonal one it takes over the modes
  // both have and leaves the others zero. The integrals over the reference triangle are exact for
  // the products of the two degrees.
  constexpr std::size_t Degree = Cfg::ConvergenceOrder - 1;
  constexpr std::size_t NeighborDegree = NeighborCfg::ConvergenceOrder - 1;
  static_assert(Modes<Cfg> == (Degree + 1) * (Degree + 2) / 2);
  static_assert(Modes<NeighborCfg> == (NeighborDegree + 1) * (NeighborDegree + 2) / 2);
  const std::size_t pointsPerDirection = std::max(Degree, NeighborDegree) + 1;
  std::vector<std::array<double, 2>> points(pointsPerDirection * pointsPerDirection);
  std::vector<double> weights(points.size());
  quadrature::triangleQuadrature(points.data(), weights.data(), pointsPerDirection);
  std::vector<std::vector<double>> functions(points.size(), std::vector<double>(Modes<Cfg>));
  std::vector<std::vector<double>> neighborFunctions(points.size(),
                                                     std::vector<double>(Modes<NeighborCfg>));
  for (std::size_t point = 0; point < points.size(); ++point) {
    basis_function::face::evaluatePolynomials(
        functions[point].data(), points[point][0], points[point][1], Degree);
    basis_function::face::evaluatePolynomials(
        neighborFunctions[point].data(), points[point][0], points[point][1], NeighborDegree);
  }

  const auto converted = ConvertedT::view(buffer.data());
  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    for (std::size_t quantity = 0; quantity < ConvertedT::quantities(); ++quantity) {
      CAPTURE(quantity);
      const auto& coefficients = conversion.map[quantity];
      // the integrals of the difference against the functions of the cell, and of the magnitude of
      // the polynomial of the neighbor against them, which the difference is measured by
      std::vector<double> residual(Modes<Cfg>);
      std::vector<double> magnitude(Modes<Cfg>);
      for (std::size_t point = 0; point < points.size(); ++point) {
        double value = 0;
        for (std::size_t mode = 0; mode < Modes<Cfg>; ++mode) {
          value +=
              multisim::multisimWrap<Cfg>(converted, sim, mode, quantity) * functions[point][mode];
        }
        double expected = conversion.constant[quantity];
        for (std::size_t neighborQuantity = 0; neighborQuantity < coefficients.size();
             ++neighborQuantity) {
          for (std::size_t mode = 0; mode < Modes<NeighborCfg>; ++mode) {
            expected +=
                coefficients[neighborQuantity] *
                multisim::multisimWrap<NeighborCfg>(neighborView, sim, mode, neighborQuantity) *
                neighborFunctions[point][mode];
          }
        }
        for (std::size_t mode = 0; mode < Modes<Cfg>; ++mode) {
          residual[mode] += weights[point] * (value - expected) * functions[point][mode];
          magnitude[mode] += weights[point] * std::abs(expected * functions[point][mode]);
        }
      }
      const double scale = std::max(1e-3, *std::ranges::max_element(magnitude));
      for (std::size_t mode = 0; mode < Modes<Cfg>; ++mode) {
        CAPTURE(mode);
        CHECK(residual[mode] == doctest::Approx(0.0).epsilon(tolerance).scale(scale));
      }
    }
  }
}

/// A face towards a neighbor of the configuration `NeighborCfg`, a companion of the configuration
/// `Cfg` or its base, whose trace the cell reads as it is: the conversion leaves its traces alone.
template <typename Cfg, typename NeighborCfg>
void checkLeftAlone() {
  CellLocalInformation info{};
  info.faceTypes = {
      FaceType::Regular, FaceType::FreeSurface, FaceType::FreeSurface, FaceType::FreeSurface};
  info.neighborConfigIds = {configIdOf<NeighborCfg>(),
                            std::numeric_limits<std::uint32_t>::max(),
                            std::numeric_limits<std::uint32_t>::max(),
                            std::numeric_limits<std::uint32_t>::max()};
  kernels::ConfigBoundary<Cfg> boundary({configIdOf<Cfg>(), configIdOf<NeighborCfg>()});
  boundary.setIntervals(1.0, 0.0, 1.0);
  CHECK_FALSE(kernels::coupledFace<Cfg>(info, 0, nullptr));

  alignas(Alignment) std::array<Real<NeighborCfg>, tensor::faceTrace<NeighborCfg>::size()> trace{};
  alignas(Alignment) std::array<Real<Cfg>, tensor::faceTrace<Cfg>::size()> zeroTrace{};
  alignas(Alignment) std::array<Real<Cfg>, tensor::faceTrace<Cfg>::size()> buffer{};
  const std::array<void*, Cell::NumFaces> faceNeighbors{trace.data(), nullptr, nullptr, nullptr};
  const std::array<Real<Cfg>*, Cell::NumFaces> traceBuffers{
      buffer.data(), nullptr, nullptr, nullptr};
  const std::array<Real<Cfg>*, Cell::NumFaces> couplings{};
  std::array<const Real<Cfg>*, Cell::NumFaces> neighborTraces{};
  std::array<const Real<Cfg>*, Cell::NumFaces> coupledTraces{};
  boundary.computeNeighborTraces(info,
                                 couplings,
                                 faceNeighbors,
                                 zeroTrace.data(),
                                 traceBuffers,
                                 neighborTraces,
                                 coupledTraces);
  CHECK(neighborTraces[0] == nullptr);
  CHECK(coupledTraces[0] == nullptr);
}

#ifdef ACL_DEVICE
/// Converts what a neighbor of the configuration `NeighborCfg` wrote on a face with the batched
/// kernels on the device, and compares the result with the conversion on the host, all of it.
template <typename Cfg, typename NeighborCfg>
void checkBatchedConversion() {
  using RealT = Real<Cfg>;
  using NeighborReal = Real<NeighborCfg>;
  constexpr auto Size = ConvertedTrace<Cfg, NeighborCfg>::size();
  constexpr auto NeighborSize = tensor::faceTrace<NeighborCfg>::size();
  constexpr auto CanonicalSize = tensor::canonicalTrace<NeighborCfg>::size();

  // the summation orders differ between the host and the device
  const double tolerance =
      std::is_same_v<RealT, float> || std::is_same_v<NeighborReal, float> ? 1e-5 : 1e-12;

  kernels::ConfigBoundary<Cfg> boundary({configIdOf<Cfg>(), configIdOf<NeighborCfg>()});
  boundary.setIntervals(Interval, 0.0, Interval);

  alignas(Alignment) std::array<NeighborReal, NeighborSize> trace{};
  fillTrace<NeighborCfg>(trace.data());

  alignas(Alignment) std::array<RealT, couplingSize<Cfg, NeighborCfg>()> coupling{};
  expectedConversion<Cfg, NeighborCfg>(coupling.data());

  alignas(Alignment) std::array<RealT, Size> expected{};
  convertOnHost<Cfg, NeighborCfg>(boundary, trace.data(), coupling.data(), expected.data());

  const auto& device = ::device::DeviceInstance::instance();
  memory::ManagedAllocator allocator;
  GlobalData<Cfg> globalData{};
  GlobalData<NeighborCfg> neighborGlobalData{};
  initializer::GlobalDataInitializerOnDevice::init<Cfg>(
      globalData, allocator, memory::Memkind::DeviceGlobalMemory);
  initializer::GlobalDataInitializerOnDevice::init<NeighborCfg>(
      neighborGlobalData, allocator, memory::Memkind::DeviceGlobalMemory);
  boundary.template setDeviceGlobalData<Cfg>(&globalData);
  boundary.template setDeviceGlobalData<NeighborCfg>(&neighborGlobalData);

  const auto upload = [](auto* target, const auto* source, std::size_t count) {
    memory::memcopyTyped(
        target, source, count, memory::Memkind::DeviceGlobalMemory, memory::Memkind::Standard);
  };

  auto* deviceTrace =
      static_cast<NeighborReal*>(device.api().allocGlobMem(NeighborSize * sizeof(NeighborReal)));
  using Canonical = kernels::CanonicalReal<NeighborCfg>;
  auto* deviceCanonical =
      static_cast<Canonical*>(device.api().allocGlobMem(CanonicalSize * sizeof(Canonical)));
  auto* deviceConverted = static_cast<RealT*>(device.api().allocGlobMem(Size * sizeof(RealT)));
  upload(deviceTrace, trace.data(), trace.size());
  // the coupling matrix of the shared face, as on the host
  std::vector<RealT*> deviceCoupling;
  if constexpr (TakesCoupling<Cfg, NeighborCfg>) {
    deviceCoupling = {static_cast<RealT*>(device.api().allocGlobMem(sizeof(coupling)))};
    upload(deviceCoupling[0], coupling.data(), coupling.size());
  }
  // the conversion writes all of it
  const std::vector<RealT> nan(Size, std::numeric_limits<RealT>::quiet_NaN());
  upload(deviceConverted, nan.data(), nan.size());

  {
    recording::ConditionalTable table;
    std::vector<NeighborReal*> traces{deviceTrace};
    std::vector<Canonical*> canonical{deviceCanonical};
    auto& toCanonical = table[kernels::configboundary::toCanonicalKey(configIdOf<NeighborCfg>())];
    toCanonical.set(recording::inner_keys::Wp::Id::FaceTrace, traces);
    toCanonical.set(recording::inner_keys::Wp::Id::CanonicalTrace, canonical);
    std::vector<RealT*> converted{deviceConverted};
    const auto key =
        kernels::FamilyConvertible<Cfg, NeighborCfg>
            ? kernels::configboundary::fromCanonicalKey()
            : kernels::configboundary::fromCoupledCanonicalKey(kernels::FamilyOf<NeighborCfg>);
    auto& fromCanonical = table[key];
    fromCanonical.set(recording::inner_keys::Wp::Id::CanonicalTrace, canonical);
    fromCanonical.set(recording::inner_keys::Wp::Id::FaceTraceNeighbor, converted);
    if (!deviceCoupling.empty()) {
      fromCanonical.set(recording::inner_keys::Wp::Id::Coupling, deviceCoupling);
    }

    parallel::runtime::StreamRuntime runtime;
    boundary.computeBatchedNeighborTraces(table, runtime);
    runtime.wait();
  }

  std::vector<RealT> actual(Size);
  device.api().copyFrom(actual.data(), deviceConverted, actual.size() * sizeof(RealT));
  for (std::size_t i = 0; i < actual.size(); ++i) {
    CAPTURE(i);
    CHECK(actual[i] == doctest::Approx(expected[i]).epsilon(tolerance).scale(1.0));
  }

  for (auto* pointer : deviceCoupling) {
    device.api().freeGlobMem(pointer);
  }
  device.api().freeGlobMem(deviceConverted);
  device.api().freeGlobMem(deviceCanonical);
  device.api().freeGlobMem(deviceTrace);
}
#endif

} // namespace configboundarytest

TEST_CASE("The canonical form of a family has the quantities of its Riemann problem") {
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (generated::ConfigBoundaryKernels<Cfg>::ToCanonicalHost) {
      CAPTURE(configName(configValue(configIdOf<Cfg>())));
      using Material = model::MaterialOf<Cfg>;
      constexpr auto Count = generated::ConfigBoundaryKernels<Cfg>::CanonicalQuantities;
      if constexpr (configboundarytest::DamagedConfig<Cfg>) {
        // that of a damaged solid reads all that the cells transport
        REQUIRE(Count == configboundarytest::Quantities<Cfg>);
      } else {
        using RiemannQuantities = model::RiemannQuantitiesOf<Material>;
        REQUIRE(Count == RiemannQuantities::NumQuantities);
        REQUIRE(Count <= configboundarytest::Quantities<Cfg>);
        // the leading quantities of the configuration, in the order of the Riemann problem
        for (std::size_t quantity = 0; quantity < Count; ++quantity) {
          CHECK(Material::Quantities[quantity] == RiemannQuantities::Quantities[quantity]);
        }
      }
    }
  });
}

TEST_CASE("The canonical forms are in double precision if and only if a configuration is") {
  bool anyDouble = false;
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    anyDouble = anyDouble || std::is_same_v<Real<Cfg>, double>;
  });
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    CAPTURE(configName(configValue(configIdOf<Cfg>())));
    CHECK(std::is_same_v<kernels::CanonicalReal<Cfg>, double> == anyDouble);
  });
}

TEST_CASE("The trace of a neighbor of another configuration converts into the one of the cell") {
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    forEachConfig([&](auto neighborCfg) {
      using NeighborCfg = decltype(neighborCfg);
      if constexpr (!std::is_same_v<Cfg, NeighborCfg> && kernels::Convertible<Cfg, NeighborCfg>) {
        const auto cell = configName(configValue(configIdOf<Cfg>()));
        const auto neighbor = configName(configValue(configIdOf<NeighborCfg>()));
        CAPTURE(cell);
        CAPTURE(neighbor);
        if (kernels::traceCompatible(configIdOf<Cfg>(), configIdOf<NeighborCfg>())) {
          // a companion of the configuration (see OperatorVariant), whose trace the cell reads as
          // it is: the conversion leaves the face alone
          configboundarytest::checkLeftAlone<Cfg, NeighborCfg>();
        } else {
          configboundarytest::checkConversion<Cfg, NeighborCfg>();
        }
      }
    });
  });
}

TEST_CASE("Cells of any two media can share a face") {
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    forEachConfig([&](auto neighborCfg) {
      using NeighborCfg = decltype(neighborCfg);
      const auto cell = configName(configValue(configIdOf<Cfg>()));
      const auto neighbor = configName(configValue(configIdOf<NeighborCfg>()));
      CAPTURE(cell);
      CAPTURE(neighbor);
      if constexpr (Cfg::NumSimulations != NeighborCfg::NumSimulations) {
        CHECK_FALSE(kernels::convertible(configIdOf<Cfg>(), configIdOf<NeighborCfg>()));
      } else {
        const bool readsTrace =
            kernels::traceCompatible(configIdOf<Cfg>(), configIdOf<NeighborCfg>()) ||
            kernels::convertible(configIdOf<Cfg>(), configIdOf<NeighborCfg>());
        CHECK(readsTrace);
        // a companion and a damaged solid take a corrector of their own towards other media
        constexpr bool Corrector = NodalMaterial<Cfg> || configboundarytest::DamagedConfig<Cfg>;
        if constexpr (kernels::FamilyOf<Cfg> != kernels::FamilyOf<NeighborCfg>) {
          CHECK(kernels::TakesCorrector<Cfg, NeighborCfg> == Corrector);
        }
      }
    });
  });
}

#ifdef ACL_DEVICE
TEST_CASE("On GPUs a neighbor of another configuration converts as on the host") {
  const auto& device = ::device::DeviceInstance::instance();
  device.api().setDevice(0);
  device.api().initialize();

  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    forEachConfig([&](auto neighborCfg) {
      using NeighborCfg = decltype(neighborCfg);
      if constexpr (!std::is_same_v<Cfg, NeighborCfg> &&
                    kernels::DeviceConvertible<Cfg, NeighborCfg>) {
        const auto cell = configName(configValue(configIdOf<Cfg>()));
        const auto neighbor = configName(configValue(configIdOf<NeighborCfg>()));
        CAPTURE(cell);
        CAPTURE(neighbor);
        // (a companion of the configuration is read as it is, see the test on the host)
        if (!kernels::traceCompatible(configIdOf<Cfg>(), configIdOf<NeighborCfg>())) {
          configboundarytest::checkBatchedConversion<Cfg, NeighborCfg>();
        }
      }
    });
  });

  // as in main(); otherwise, the device is torn down only by static destructors at exit
  device.api().finalize();
}
#endif

} // namespace seissol::unit_test
