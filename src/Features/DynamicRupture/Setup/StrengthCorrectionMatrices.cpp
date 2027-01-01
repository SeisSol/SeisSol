// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "StrengthCorrectionMatrices.h"

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Real.h"
#include "Core/Common/Unit.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Monitoring/Stopwatch.h"
#include "Core/Parallel/MPI.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Setup/FacePatch.h"
#include "Features/DynamicRupture/Setup/StrengthCorrection.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryFields.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryStorage.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/CommonDatastructures.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cstddef>
#include <iterator>
#include <map>
#include <mpi.h>
#include <optional>
#include <type_traits>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::dr {

namespace {

/// What the matrices of all faces of a configuration have in common.
struct ConfigSolver {
  StrengthCorrection correction;
  /// the polynomials of StrengthCorrection::matrix() at the quadrature points: points x polynomials
  Eigen::MatrixXd polynomials;

  /// for the quadrature points that are the columns of `points`
  ConfigSolver(StrengthCorrection::Fields fields, const Eigen::Matrix2Xd& points)
      : correction(std::move(fields)),
        polynomials(points.cols(), correction.polynomialsAt(points.col(0)).cols()) {
    for (Eigen::Index i = 0; i < points.cols(); ++i) {
      polynomials.row(i) = correction.polynomialsAt(points.col(i));
    }
  }
};

/// A face in the storage, by its layer and its place there.
struct StoredFace {
  std::size_t layer{};
  std::size_t place{};
};

/// The solvers of the configurations in which faces of the faults lie.
std::map<ConfigId, ConfigSolver> makeSolvers(const DynamicRupture::Storage& faces) {
  std::map<ConfigId, ConfigSolver> solvers;
  for (const auto& layer : faces.leaves(Ghost)) {
    const auto config = layer.getIdentifier().config;
    if (layer.size() == 0 || solvers.contains(config)) {
      continue;
    }
    dispatchConfig(config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      if constexpr (LTSWeakSymmetry::Available<Cfg>) {
        namespace fields = weakSymmetryFields::init;
        const auto view = init::quadpointsF64<Cfg>::view::create(init::quadpointsF64<Cfg>::Values);
        Eigen::Matrix2Xd points(2, misc::NumBoundaryGaussPoints<Cfg>);
        for (Eigen::Index i = 0; i < points.cols(); ++i) {
          points.col(i) << view(i, 0), view(i, 1);
        }
        solvers.try_emplace(
            config,
            StrengthCorrection::Fields{.order = Cfg::ConvergenceOrder,
                                       .within = weaksymmetry::tableOfSides<fields::within<Cfg>>(),
                                       .above = weaksymmetry::tableOfSides<fields::above<Cfg>>()},
            points);
      }
    });
  }
  return solvers;
}

double poissonsRatioOf(const model::IsotropicWaveSpeeds& material) {
  const double pWave = misc::square(material.pWaveVelocity);
  const double sWave = misc::square(material.sWaveVelocity);
  return (pWave - 2 * sWave) / (2 * (pWave - sWave));
}

/// The mean Poisson's ratio of the cells on both sides of a face.
double poissonsRatioAt(const DynamicRupture::Layer& layer, std::size_t place) {
  return (poissonsRatioOf(layer.var<DynamicRupture::WaveSpeedsPlus>()[place]) +
          poissonsRatioOf(layer.var<DynamicRupture::WaveSpeedsMinus>()[place])) /
         2;
}

/// Gives the face with the place `place` in `layer` its matrix, by the values `atPoints` (points x
/// amplitudes), and the places of the amplitudes.
template <typename Cfg>
void setFace(const Eigen::MatrixXd& atPoints, DynamicRupture::Layer& layer, std::size_t place) {
  auto& matrix = layer.var<DynamicRupture::StrengthCorrectionMatrix>(Cfg())[place];
  for (std::size_t amplitude = 0; amplitude < std::size(matrix); ++amplitude) {
    std::fill(std::begin(matrix[amplitude]), std::end(matrix[amplitude]), 0);
    for (Eigen::Index point = 0; point < atPoints.rows(); ++point) {
      matrix[amplitude][point] = static_cast<Real<Cfg>>(atPoints(point, amplitude));
    }
  }

  using DerivativePlus = std::conditional_t<isDeviceOn(),
                                            DynamicRupture::TimeDerivativePlusDevice,
                                            DynamicRupture::TimeDerivativePlus>;
  using DerivativeMinus = std::conditional_t<isDeviceOn(),
                                             DynamicRupture::TimeDerivativeMinusDevice,
                                             DynamicRupture::TimeDerivativeMinus>;
  layer.var<DynamicRupture::StepAmplitudesPlus>(Cfg())[place] =
      LTSWeakSymmetry::amplitudesBehind<Cfg>(layer.var<DerivativePlus>(Cfg())[place]);
  layer.var<DynamicRupture::StepAmplitudesMinus>(Cfg())[place] =
      LTSWeakSymmetry::amplitudesBehind<Cfg>(layer.var<DerivativeMinus>(Cfg())[place]);
}

} // namespace

void initializeStrengthCorrectionMatrices(const geometry::MeshReader& mesh,
                                          DynamicRupture::Storage& faces) {
  Stopwatch stopwatch;
  stopwatch.start();

  const FacePatches patches(mesh);
  const auto solvers = makeSolvers(faces);

  // the faces of the storage by those of the mesh, of which it may have several copies
  std::vector<std::vector<StoredFace>> copiesOf(mesh.getFault().size());
  for (const auto& layer : faces.leaves(Ghost)) {
    const auto* information = layer.var<DynamicRupture::FaceInformation>();
    for (std::size_t place = 0; place < layer.size(); ++place) {
      copiesOf[information[place].meshFace].push_back({.layer = layer.id(), .place = place});
    }
  }

  // how many faces there are, and how many of them have no matrix
  std::size_t count = 0;
  std::size_t countWithout = 0;
#pragma omp parallel for schedule(dynamic) reduction(+ : count, countWithout)
  for (std::size_t face = 0; face < copiesOf.size(); ++face) {
    auto patch = patches.of(face);
    const bool isPlane = flatten(patch);

    // the copies differ in their material at most
    std::optional<std::pair<ConfigId, double>> solved;
    Eigen::MatrixXd atPoints;
    bool hasMatrix = false;
    for (const auto& copy : copiesOf[face]) {
      auto& layer = faces.layer(copy.layer);
      const auto config = layer.getIdentifier().config;
      const auto& solver = solvers.at(config);
      const std::pair wanted{config, poissonsRatioAt(layer, copy.place)};
      if (solved != wanted) {
        const auto matrix = isPlane ? solver.correction.matrix(patch, wanted.second) : std::nullopt;
        hasMatrix = matrix.has_value();
        atPoints =
            hasMatrix ? Eigen::MatrixXd(solver.polynomials * *matrix) : Eigen::MatrixXd::Zero(0, 0);
        solved = wanted;
      }
      dispatchConfig(config, [&](auto cfg) {
        using Cfg = decltype(cfg);
        if constexpr (LTSWeakSymmetry::Available<Cfg>) {
          setFace<Cfg>(atPoints, layer, copy.place);
        }
      });
    }

    // (a face between two ranks counts on the one that has the plus side)
    if (mesh.getFault()[face].element.hasValue()) {
      count += 1;
      countWithout += hasMatrix ? 0 : 1;
    }
  }

  std::array<std::size_t, 2> counts{count, countWithout};
  Mpi::mpi.allreduceContainer(counts, MPI_SUM);
  logInfo() << "The strength leaves out the normal stress that the cells at the faults make up, at"
            << counts[0] - counts[1] << "faces; this took"
            << UnitTime.formatPrefix(stopwatch.stop()).c_str() << "to set up.";
  if (counts[1] > 0) {
    logInfo() << "It does not at" << counts[1]
              << "faces, at which the fault branches or next to which it has too sharp a bend.";
  }
}

} // namespace seissol::dr
