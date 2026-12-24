// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_WEIGHTADJUSTED_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_WEIGHTADJUSTED_T_H_

// A weight-adjusted cell lifts its face terms without material into a buffer of its own and
// applies the inverse weight of its medium at the sample points once they are all in
// (WeightAdjustable). Checked here, besides the inverse weight itself (InverseWeight.t.h), which
// makes the two lifts the same where the material does not vary:
//
// - the flux without material decomposes into the scalars of a face;
// - the kernel that applies the weight, against the matrices it is made of, where the material
//   differs from sample to sample;
// - with one material for the cell, what a weight-adjusted cell adds -- the volume term and the
//   correctors of its faces -- is what a cell that lifts with the material adds, to the field or
//   to the extended field of the solver that keeps the memory variables apart (the lift of a fault
//   face is checked with the faults, see FaultFlux.t.h);
// - which cells are weight-adjusted, and how much shorter their time step is.

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "FaceTraces.h"
#include "GeneratedCode/coefficients.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "InverseWeight.t.h"
#include "MaterialBuilders.h"
#include "NodalCorrector.t.h" // IWYU pragma: keep
#include "TestConfigs.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/MaterialPoints.h"
#include "WavePropagation/Setup/WeightAdjusted.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WeightApplication.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <vector>

namespace seissol::unit_test {

namespace weightadjusted {

/// The operator of a face without material -- the Godunov state times the coefficient matrix
/// without material -- is made of the scalars per point the flux of a face carries, as the one
/// with the material is (see "Flux decomposition"); a weight-adjusted face fills fewer of them.
template <typename Cfg>
void unweightedFluxDecomposes() {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  constexpr std::size_t N = tensor::QgodLocal<Cfg>::Shape[0];
  constexpr std::size_t Columns = tensor::star<Cfg>::Shape[0][1];
  using Matrix = Eigen::Matrix<double, N, Columns>;

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261019);
  const auto check = [&](bool acousticLocal, bool acousticNeighbor, FaceType faceType) {
    for (std::size_t sample = 0; sample < 32; ++sample) {
      const auto local = coefficients::configuredMaterial<Material>(rng, acousticLocal);
      const auto neighbor = faceType == FaceType::Regular
                                ? coefficients::configuredMaterial<Material>(rng, acousticNeighbor)
                                : local;
      alignas(Alignment) std::array<real, tensor::QgodLocal<Cfg>::size()> localData{};
      alignas(Alignment) std::array<real, tensor::QgodNeighbor<Cfg>::size()> neighborData{};
      auto godLocal = init::QgodLocal<Cfg>::view::create(localData.data());
      auto godNeighbor = init::QgodNeighbor<Cfg>::view::create(neighborData.data());
      seissol::model::getTransposedGodunovState(local, neighbor, faceType, godLocal, godNeighbor);
      // both sides contract with the matrix of the local material, see fluxScalarsOfNode
      Matrix unweighted = Matrix::Zero();
      seissol::model::getTransposedUnweightedCoefficientMatrix<Cfg>(local, 0, unweighted);

      // a face without another cell behind it has no neighbour operator to decompose: the
      // setup poisons it on purpose
      const bool hasNeighbor = faceType == FaceType::Regular;
      for (const bool plus :
           hasNeighbor ? std::vector<bool>{true, false} : std::vector<bool>{true}) {
        Matrix reference = Matrix::Zero();
        for (std::size_t row = 0; row < N; ++row) {
          for (std::size_t k = 0; k < N; ++k) {
            const auto& view = plus ? godLocal : godNeighbor;
            if (view.isInRange(row, k)) {
              reference.row(row) += view(row, k) * unweighted.row(k);
            }
          }
        }
        std::array<double, seissol::generated::OperatorTables<Cfg>::FluxNumCoefficients> scalars{};
        for (std::size_t a = 0; a < scalars.size(); ++a) {
          const auto& source = seissol::generated::OperatorTables<Cfg>::FluxCoefficientSources[a];
          scalars[a] = reference(source.row, source.column);
        }
        Matrix candidate = Matrix::Zero();
        for (const auto& entry : seissol::generated::OperatorTables<Cfg>::FluxCoefficientEntries) {
          candidate(entry.row, entry.column) += entry.factor * scalars[entry.coefficient];
        }
        const double scale = std::max(1.0, reference.cwiseAbs().maxCoeff());
        for (std::size_t row = 0; row < N; ++row) {
          for (std::size_t column = 0; column < Columns; ++column) {
            REQUIRE(candidate(row, column) == doctest::Approx(reference(row, column))
                                                  .epsilon(coefficients::tolerance<Cfg>(1e-14))
                                                  .scale(scale));
          }
        }
      }
    }
  };
  check(false, false, FaceType::Regular);
  check(true, false, FaceType::Regular);
  check(false, true, FaceType::Regular);
  check(true, true, FaceType::Regular);
  check(false, false, FaceType::FreeSurface);
  check(true, true, FaceType::FreeSurface);
}

/// The kernel against the matrices it is made of: the buffer read at the sample points, times the
/// inverse weight of the material of every point, projected back and added. The rows beyond the
/// quantities of the medium -- what a face lifts for the memory variables -- carry no material and
/// are added as they are, but for the 1 / J of a cell that may be curved.
template <typename Cfg>
void kernelAgainstMatrices() {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  constexpr std::size_t Points = tensor::materialEval<Cfg>::Shape[0];
  constexpr std::size_t Basis = tensor::materialEval<Cfg>::Shape[1];
  constexpr std::size_t Quantities = Lifted<Cfg>::Quantities;
  constexpr std::size_t Weighted = seissol::model::totalExtent(Material::PrimaryGroups);
  constexpr std::size_t Size = Lifted<Cfg>::Tensor::size();
  static_assert(Points == MaterialSampleCount<Cfg>);
  static_assert(Weighted <= Quantities);
  static_assert(kernels::size<tensor::fluxBuffer<Cfg>>() == Size);

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261016);
  // the views only read, but take their data mutable
  // NOLINTBEGIN(cppcoreguidelines-pro-type-const-cast)
  const Eigen::MatrixXd evaluate = nodalcorrector::denseOf(
      init::materialEval<Cfg>::view::create(const_cast<real*>(init::materialEval<Cfg>::Values)),
      Points,
      Basis);
  const Eigen::MatrixXd project =
      nodalcorrector::denseOf(init::materialProject<Cfg>::view::create(
                                  const_cast<real*>(init::materialProject<Cfg>::Values)),
                              Basis,
                              Points);
  // NOLINTEND(cppcoreguidelines-pro-type-const-cast)

  for (std::size_t sample = 0; sample < 3; ++sample) {
    // a material of its own at every point, a fluid among them where the medium has shear; and
    // where a cell may be curved, a 1 / J of its own at every point, which the weight carries
    LocalIntegrationData<Cfg> local{};
    std::vector<Eigen::MatrixXd> weights;
    // (drawn from there only) NOLINTNEXTLINE(misc-const-correctness)
    std::uniform_real_distribution<double> inverseDeterminant(0.3, 3.0);
    for (std::size_t point = 0; point < Points; ++point) {
      const auto material = coefficients::configuredMaterial<Material>(rng, point % 7 == 3);
      const auto values = seissol::model::getStarCoefficients<Cfg>(material);
      for (std::size_t a = 0; a < values.size(); ++a) {
        local.materialCoefficients[a][point] = values[a];
      }
      weights.emplace_back(inverseweight::inverseWeight<Material, Weighted>(material));
      if constexpr (Curvilinear<Cfg>) {
        local.weightScale[point] = static_cast<real>(inverseDeterminant(rng));
        weights.back() *= static_cast<double>(local.weightScale[point]);
      }
    }

    alignas(Alignment) std::array<real, Size> buffer{};
    alignas(Alignment) std::array<real, Size> start{};
    fillRandom(buffer, rng);
    fillRandom(start, rng);
    alignas(Alignment) std::array<real, Size> update = start;
    applyWeight<Cfg>(buffer.data(), update.data(), local);

    alignas(Alignment) std::array<real, Size> expectedData{};
    auto expectedView = Lifted<Cfg>::Init::view::create(expectedData.data());
    for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
      const Eigen::MatrixXd lifted =
          fieldOf<Cfg>(Lifted<Cfg>::Init::view::create(buffer.data()), simulation);
      const Eigen::MatrixXd values = evaluate * lifted.leftCols(Weighted);
      Eigen::MatrixXd product = Eigen::MatrixXd::Zero(Points, Weighted);
      for (std::size_t point = 0; point < Points; ++point) {
        product.row(point) = values.row(point) * weights[point];
      }
      Eigen::MatrixXd expected =
          fieldOf<Cfg>(Lifted<Cfg>::Init::view::create(start.data()), simulation);
      expected.leftCols(Weighted) += project * product;
      Eigen::MatrixXd memory = lifted.rightCols(Quantities - Weighted);
      if constexpr (Curvilinear<Cfg>) {
        Eigen::MatrixXd atPoints = evaluate * memory;
        for (std::size_t point = 0; point < Points; ++point) {
          atPoints.row(point) *= static_cast<double>(local.weightScale[point]);
        }
        memory = project * atPoints;
      }
      expected.rightCols(Quantities - Weighted) += memory;
      auto sliced = multisim::simtensor<Cfg>(expectedView, simulation);
      for (std::size_t row = 0; row < Basis; ++row) {
        for (std::size_t column = 0; column < Quantities; ++column) {
          sliced(row, column) = expected(row, column);
        }
      }
    }
    requireSameUpdate<Cfg>(update.data(), expectedData.data());
  }
}

/// With one material for the cell, what a weight-adjusted cell adds -- its volume term, and the
/// correctors its faces lift without material into its buffer, with the weight applied to them --
/// is what a cell adds that lifts with the material. Every face takes a path of its own: a regular
/// face both traces, a free surface its mirrored state, a fault face the subtraction of its own
/// trace.
template <typename Cfg>
void sameWhereConstant() {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  constexpr std::size_t Size = Lifted<Cfg>::Tensor::size();

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261017);
  const auto cell = nodalcorrector::testCell();
  const std::array<FaceType, Cell::NumFaces> faceTypes{
      FaceType::Regular, FaceType::FreeSurface, FaceType::DynamicRupture, FaceType::Regular};

  for (std::size_t sample = 0; sample < 3; ++sample) {
    // a fluid as well, where the medium has shear: its shear stresses reach no velocity
    const auto material = coefficients::configuredMaterial<Material>(rng, sample == 2);
    const auto field = [&](const nodalcorrector::VectorT& /*x*/) { return material; };

    LocalIntegrationData<Cfg> plainLocal{};
    LocalIntegrationData<Cfg> adjustedLocal{};
    std::array<std::array<real, tensor::AplusT<Cfg>::size()>, Cell::NumFaces> weakAplus{};
    nodalcorrector::setupCell<Cfg>(cell, field, faceTypes, plainLocal, weakAplus, false);
    nodalcorrector::setupCell<Cfg>(cell, field, faceTypes, adjustedLocal, weakAplus, true);

    alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> dofs{};
    fillRandom(dofs, rng);

    // The traces of the cell on its faces, and what the neighbours write there: the trace of a
    // field of their own on another face of theirs, each in its own parametrisation of the face. A
    // face without neighbour reads zero there.
    alignas(Alignment) std::array<FaceTraceT<Cfg>, Cell::NumFaces> own{};
    alignas(Alignment) std::array<FaceTraceT<Cfg>, Cell::NumFaces> across{};
    for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
      writeFaceTrace<Cfg>(dofs.data(), side, own[side].data());
      if (faceTypes[side] == FaceType::Regular) {
        alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> neighbor{};
        fillRandom(neighbor, rng);
        writeFaceTrace<Cfg>(neighbor.data(), (side + 1) % Cell::NumFaces, across[side].data());
      }
    }

    // the faces, lifted with the operators the setup gave them into `target`
    const auto addFaces = [&](const LocalIntegrationData<Cfg>& local, real* target) {
      for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
        if (appliesFaceCorrector<Cfg>(faceTypes[side])) {
          applyFaceCorrector<Cfg>(own[side].data(), across[side].data(), local, side, target);
        }
      }
    };

    alignas(Alignment) std::array<real, Size> plain{};
    Lifted<Cfg>::addVolume(dofs.data(), plain.data(), plainLocal);
    addFaces(plainLocal, plain.data());

    alignas(Alignment) std::array<real, Size> adjusted{};
    alignas(Alignment) std::array<real, Size> buffer{};
    Lifted<Cfg>::addVolume(dofs.data(), adjusted.data(), adjustedLocal);
    addFaces(adjustedLocal, buffer.data());
    applyWeight<Cfg>(buffer.data(), adjusted.data(), adjustedLocal);

    requireSameUpdate<Cfg>(adjusted.data(), plain.data(), 1.0 / CellSize);
  }
}

} // namespace weightadjusted

TEST_CASE_TEMPLATE("The flux without material decomposes into the scalars of a face" *
                       doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  // only the faces of a build of one configuration carry such scalars, and only its cells can be
  // weight-adjusted
  if constexpr (WeightAdjustable<Cfg> && NodalFlux<Cfg>) {
    weightadjusted::unweightedFluxDecomposes<Cfg>();
  }
}

TEST_CASE("Which cells are weight-adjusted, and their time step" * doctest::test_suite("model")) {
  using seissol::initializer::ImpedanceSpread;
  using seissol::initializer::isWeightAdjusted;
  using seissol::initializer::weightAdjustedTimestepScale;
  const auto spreadOf = [](const auto& materials) {
    ImpedanceSpread spread;
    for (const auto& material : materials) {
      spread.add(material);
    }
    return spread;
  };

  SUBCASE("one material") {
    const auto material = coefficients::elastic(2500.0, 3e10, 2e10);
    const auto spread = spreadOf(std::vector{material, material, material});
    REQUIRE(spread.ratio() == doctest::Approx(1.0));
    for (std::size_t order = 2; order <= 8; ++order) {
      REQUIRE(spread.timestepFactor(order) == doctest::Approx(1.0));
    }
    REQUIRE_FALSE(isWeightAdjusted(spread.ratio(), 1.0, 2.0, 1.5));
  }
  SUBCASE("a jump in the bulk modulus by 25") {
    // the acoustic case of the prototype: an impedance ratio of 5, the factor c / 5
    const auto spread =
        spreadOf(std::vector{coefficients::acoustic(1.0, 1.0), coefficients::acoustic(1.0, 25.0)});
    REQUIRE(spread.ratio() == doctest::Approx(5.0));
    for (std::size_t order = 2; order <= 8; ++order) {
      REQUIRE(spread.timestepFactor(order) ==
              doctest::Approx(weightAdjustedTimestepScale(order) / 5.0));
    }
    // a jump that accounts for a ratio of 3 of it, and a smooth spread that leaves 1.2 to the jump
    REQUIRE(isWeightAdjusted(spread.ratio(), 3.0, 2.0, 1.5));
    REQUIRE_FALSE(isWeightAdjusted(spread.ratio(), 3.0, 5.0, 1.5));
    REQUIRE_FALSE(isWeightAdjusted(spread.ratio(), 3.0, 0.0, 1.5));
    REQUIRE_FALSE(isWeightAdjusted(spread.ratio(), 1.2, 2.0, 1.5));
    // without the jump test, every cell that spreads by more than the ratio
    REQUIRE(isWeightAdjusted(spread.ratio(), 1.2, 2.0, 1.0));
    REQUIRE(isWeightAdjusted(spread.ratio(), 1.0, 2.0, 0.0));
  }
  SUBCASE("what the orders permit") {
    // orders 4 and 6 permit the least of those measured, and an order not measured no more
    for (std::size_t order = 2; order <= 8; ++order) {
      REQUIRE(weightAdjustedTimestepScale(order) >= weightAdjustedTimestepScale(4));
    }
    REQUIRE(weightAdjustedTimestepScale(4) == 1.0);
    REQUIRE(weightAdjustedTimestepScale(6) == weightAdjustedTimestepScale(4));
    for (const std::size_t order : {2, 7, 8}) {
      REQUIRE(weightAdjustedTimestepScale(order) == weightAdjustedTimestepScale(4));
    }
    // never longer than the one the wave speeds permit: a spread of 1.5 at order 3
    const auto spread =
        spreadOf(std::vector{coefficients::acoustic(1.0, 1.0), coefficients::acoustic(1.0, 2.25)});
    REQUIRE(spread.ratio() == doctest::Approx(1.5));
    REQUIRE(spread.timestepFactor(3) == 1.0);
  }
  SUBCASE("the shear waves count with their speed") {
    // the P impedances agree and the S impedances differ by 5, the faster S wave half as fast as
    // the P waves: c / 5 for the S waves, weighed with that half
    const auto soft = coefficients::elastic(1.0, 1.0, 98.0);
    const auto hard = coefficients::elastic(1.0, 25.0, 50.0);
    const auto spread = spreadOf(std::vector{soft, hard});
    REQUIRE(spread.ratio() == doctest::Approx(5.0));
    REQUIRE(spread.timestepFactor(4) == doctest::Approx(1.0 / (0.5 * 5.0)));
  }
  SUBCASE("a point without shear has no shear impedance") {
    const auto solid = coefficients::elastic(2500.0, 3e10, 2e10);
    const auto fluid = coefficients::elastic(1000.0, 0.0, 2.25e9);
    const auto spread = spreadOf(std::vector{solid, fluid});
    const double pRatio =
        std::sqrt((solid.lambda + 2 * solid.mu) * solid.rho / (fluid.lambda * fluid.rho));
    REQUIRE(spread.ratio() == doctest::Approx(pRatio));
  }
}

TEST_CASE_TEMPLATE("A jump inside a cell, against a material that varies smoothly" *
                       doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using seissol::initializer::FacePointGenerator;
  using Jump = seissol::initializer::ImpedanceJump<Cfg>;
  using real = Real<Cfg>;
  // the samples of the material in a cell, and the points of its faces the material is read at
  // where the flux varies along a face, in reference coordinates
  const auto nodes = seissol::initializer::materialPoints<Cfg>();
  REQUIRE(nodes.size() == Jump::Samples);
  const auto facePoints = seissol::initializer::fluxPoints<Cfg>();
  const auto facePointAt = [&](std::size_t point) {
    return FacePointGenerator::referencePoint(
        facePoints, point / facePoints.size(), point % facePoints.size());
  };
  const auto faceBasis = Jump::faceBasis(facePointAt);
  // the material `materialAt` gives at every sample of the cell and at those points, in reference
  // coordinates
  const auto jumpOf = [&](const auto& materialAt) {
    Jump jump(faceBasis);
    for (std::size_t sample = 0; sample < Jump::Samples; ++sample) {
      jump.add(sample, materialAt(nodes[sample][0], nodes[sample][1], nodes[sample][2]));
    }
    if constexpr (Jump::FacePoints > 0) {
      for (std::size_t point = 0; point < Jump::FacePoints; ++point) {
        const auto xi = facePointAt(point);
        jump.addFace(point, materialAt(xi[0], xi[1], xi[2]));
      }
    }
    return jump.ratio();
  };
  // the impedances scaled by `factor`: the moduli by its square, the density kept
  const auto scaled = [](double factor) {
    return coefficients::elastic(2500.0, 3e10 * factor * factor, 2e10 * factor * factor);
  };

  SUBCASE("the modes at the points of the faces") {
    // the basis the samples are fitted in, evaluated at the samples, is the one the projection
    // reads them with (init::materialEval); the view only reads, but takes its data mutable
    // NOLINTNEXTLINE(cppcoreguidelines-pro-type-const-cast)
    const auto evaluate =
        init::materialEval<Cfg>::view::create(const_cast<real*>(init::materialEval<Cfg>::Values));
    for (std::size_t sample = 0; sample < Jump::Samples; ++sample) {
      const auto basis = Jump::faceBasis([&](std::size_t /*point*/) {
        return std::array<double, Cell::Dim>{nodes[sample][0], nodes[sample][1], nodes[sample][2]};
      });
      for (std::size_t point = 0; point < Jump::FacePoints; ++point) {
        for (std::size_t mode = 0; mode < Jump::FitModes; ++mode) {
          const double expected = evaluate.isInRange(sample, mode) ? evaluate(sample, mode) : 0.0;
          REQUIRE(basis[point][mode] == doctest::Approx(expected));
        }
      }
    }
  }
  SUBCASE("a smooth material") {
    // impedances that grow exponentially along a direction, by a factor of 49 over the cell, and
    // with the square of a coordinate, by 55: their logarithms are a polynomial of degree one,
    // which the projection follows exactly from order 3 on, and of degree two, from order 4 on --
    // at the samples and at the points of the faces alike
    if constexpr (Cfg::ConvergenceOrder >= 3) {
      REQUIRE(jumpOf([&](double x, double y, double z) {
                return scaled(std::exp(2.3 * x - 1.6 * y + 0.9 * z));
              }) == doctest::Approx(1.0));
    }
    if constexpr (Cfg::ConvergenceOrder >= 4) {
      REQUIRE(jumpOf([&](double x, double y, double z) {
                return scaled(std::exp(4.0 * (x + y + z) * (x + y + z)));
              }) == doctest::Approx(1.0));
    }
  }
  SUBCASE("a jump") {
    // by 10 across a plane through the cell, of which every order and both sets of samples keep
    // more than a factor of five, with the points of the faces or without
    REQUIRE(jumpOf([&](double x, double y, double z) {
              return scaled(x + y + z < 0.5 ? 1.0 : 10.0);
            }) > 5.0);
    // the same in the shear modulus alone, the P impedance kept
    REQUIRE(jumpOf([&](double x, double y, double z) {
              const double mu = x + y + z < 0.5 ? 4e8 : 4e10;
              return coefficients::elastic(2500.0, mu, 1.2e11 - 2.0 * mu);
            }) > 5.0);
  }
  SUBCASE("a jump next to a face") {
    // between the face zeta = 0 and the samples nearest to it, which only the points of that face
    // see, pulled into the cell by far less: what the samples give misses it, the points of the
    // face do not, where the flux reads the material there
    double nearest = 1.0;
    for (std::size_t sample = 0; sample < Jump::Samples; ++sample) {
      nearest = std::min(nearest, nodes[sample][2]);
    }
    const double ratio = jumpOf([&](double /*x*/, double /*y*/, double z) {
      return scaled(z < 0.5 * nearest ? 10.0 : 1.0);
    });
    if constexpr (Jump::FacePoints > 0) {
      REQUIRE(ratio > 5.0);
    } else {
      REQUIRE(ratio == doctest::Approx(1.0));
    }
  }
  SUBCASE("a fluid among the samples") {
    // where the shear modulus vanishes at some samples only, it jumps, by any ratio
    REQUIRE(std::isinf(jumpOf([&](double x, double y, double z) {
      return x + y + z < 0.5 ? coefficients::elastic(1000.0, 0.0, 2.25e9)
                             : coefficients::elastic(2500.0, 3e10, 2e10);
    })));
    // and a fluid throughout has no shear impedance to fit
    if constexpr (Cfg::ConvergenceOrder >= 3) {
      REQUIRE(jumpOf([&](double x, double y, double /*z*/) {
                return coefficients::elastic(1000.0, 0.0, 2.25e9 * std::exp(x - y));
              }) == doctest::Approx(1.0));
    }
  }
}

TEST_CASE_TEMPLATE("Applying the inverse weight against the matrices it is made of" *
                       doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  // only a build of one configuration has cells that can be weight-adjusted
  if constexpr (WeightAdjustable<Cfg>) {
    weightadjusted::kernelAgainstMatrices<Cfg>();
  }
}

TEST_CASE_TEMPLATE("A weight-adjusted cell adds what a plain one does where the material does not "
                   "vary" *
                       doctest::test_suite("model"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  // a cell whose faces have no other form is compared with the matrices (NodalCorrector.t.h)
  if constexpr (WeightAdjustable<Cfg> && !AlwaysWeightAdjusted<Cfg>) {
    weightadjusted::sameWhereConstant<Cfg>();
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_WEIGHTADJUSTED_T_H_
