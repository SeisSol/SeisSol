// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Features/InitialConditions/Physics/Scenario/Scenarios.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/MaterialType.h"
#include "Core/Numerical/Eigenvalues.h"
#include "Features/InitialConditions/InitializationParameters.h"
#include "Features/InitialConditions/Physics/Scenario/Parameters.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/InitialField.h"

#include <Eigen/Core>
#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
// M_PI is POSIX and only declared by the C header
#include <math.h> // NOLINT(modernize-deprecated-headers)
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>
#include <yateto.h>

namespace {
/// The index of the first of the three velocities among the quantities of the material of the
/// configuration `config`.
std::size_t velocityOffsetOf(seissol::ConfigId config) {
  return seissol::dispatchConfig(config, [](auto cfg) -> std::size_t {
    return seissol::model::MaterialOf<decltype(cfg)>::VelocityOffset;
  });
}

/// Whether the material of the configuration `config` has a stress tensor, as a solid has (also
/// where it is a fluid, e.g. the elastic material with mu = 0), rather than a single isotropic
/// stress, the pressure (as the acoustic materials have): by the quantities of its tractions.
bool hasStressTensor(seissol::ConfigId config) {
  return seissol::dispatchConfig(config, [](auto cfg) {
    return seissol::model::MaterialOf<decltype(cfg)>::TractionComponents > 1;
  });
}

/// Writes the stress of a fluid at `point`: `value` on the normal stresses, no shear stress. A
/// material with a single isotropic stress (the acoustic ones) carries it as that one.
template <typename RealT>
void setFluidStress(yateto::DenseTensorView<2, RealT, unsigned>& dofs,
                    std::size_t point,
                    double value,
                    bool stressTensor) {
  if (stressTensor) {
    for (std::size_t j = 0; j < 3; ++j) {
      dofs(point, j) = value;
    }
    for (std::size_t j = 3; j < 6; ++j) {
      dofs(point, j) = 0.0;
    }
  } else {
    dofs(point, 0) = value;
  }
}

/// The degree of the spherical harmonic of physics::SphericalOcean.
constexpr int OceanDegree = 4;

/// The spherical Bessel function of the first kind of the order `order`, at least one, at `z` > 0:
/// by the recurrence over the orders where that is stable, and by its power series below.
double sphericalBesselFirst(int order, double z) {
  if (z > order + 1) {
    double lower = std::sin(z) / z;
    double value = lower / z - std::cos(z) / z;
    for (int n = 1; n < order; ++n) {
      const double next = (2 * n + 1) / z * value - lower;
      lower = value;
      value = next;
    }
    return value;
  }
  double term = 1;
  for (int n = 1; n <= order; ++n) {
    term *= z / (2 * n + 1);
  }
  double value = term;
  constexpr int MaxTerms = 100;
  for (int k = 1; k < MaxTerms; ++k) {
    term *= -z * z / (2 * k * (2 * (order + k) + 1));
    value += term;
  }
  return value;
}

/// The one of the second kind, whose recurrence is stable everywhere.
double sphericalBesselSecond(int order, double z) {
  double lower = -std::cos(z) / z;
  double value = lower / z - std::sin(z) / z;
  for (int n = 1; n < order; ++n) {
    const double next = (2 * n + 1) / z * value - lower;
    lower = value;
    value = next;
  }
  return value;
}

/// The derivative of one of the two at `z`.
template <typename FunctionT>
double sphericalBesselDerivative(const FunctionT& function, int order, double z) {
  return function(order - 1, z) - (order + 1) / z * function(order, z);
}

/// The radial function of an ocean on a sphere and its derivative at the distance `r` from the
/// center, for the factors `first` and `second` of the two Bessel functions of `waveNumber` r.
std::pair<double, double>
    oceanRadialFunction(double first, double second, double waveNumber, double r) {
  const double z = waveNumber * r;
  return {first * sphericalBesselFirst(OceanDegree, z) +
              second * sphericalBesselSecond(OceanDegree, z),
          waveNumber * (first * sphericalBesselDerivative(sphericalBesselFirst, OceanDegree, z) +
                        second * sphericalBesselDerivative(sphericalBesselSecond, OceanDegree, z))};
}

/// The factors of the two Bessel functions, up to a common one, for a radial function whose
/// derivative is zero at the distance `bottom`.
std::pair<double, double> oceanRadialFactors(double waveNumber, double bottom) {
  const double z = waveNumber * bottom;
  return {sphericalBesselDerivative(sphericalBesselSecond, OceanDegree, z),
          -sphericalBesselDerivative(sphericalBesselFirst, OceanDegree, z)};
}

/// Makes the eigenvectors of a plane-wave operator independent of the eigensolver that found them.
///
/// An eigenvector is only fixed up to a complex factor, and within the eigenspace of a repeated
/// eigenvalue (as the two S waves of an isotropic material have) up to a choice of basis. Which one
/// an eigensolver returns varies between implementations: Eigen 3.4 and 5 give the P wave of an
/// elastic material with opposite signs. A planar wave is made of the eigenvectors, so it would
/// vary along. Instead, every eigenspace gets a basis that depends on it alone: one after the
/// other, the coordinate axis that the rest of the eigenspace holds the most of (the first of
/// equal ones) is projected onto that rest, and the projection, of unit length, is the next
/// eigenvector; its coordinate on that axis is real and positive.
///
/// The eigenspace of a repeated eigenvalue is the null space of the operator minus the eigenvalue,
/// taken from its singular value decomposition, balanced as eigenvalues::computeEigenvalues
/// balances the operator: the vectors a general eigensolver returns for it may be nearly
/// dependent, and then span a space that depends on the rounding of the build (by 4e-5 for the
/// five static modes of a poroelastic planar wave, of which one is set up).
///
/// The eigenvector of values[j] is the column j of vectors, and `operatorMatrix` the plane-wave
/// operator, column by column.
void canonicalizeEigenvectors(const std::vector<std::complex<double>>& operatorMatrix,
                              const std::vector<std::complex<double>>& values,
                              std::vector<std::complex<double>>& vectors) {
  const auto count = values.size();
  const auto size = static_cast<Eigen::Index>(count);
  auto columns = yateto::DenseTensorView<2, std::complex<double>, unsigned>(
      vectors.data(), {static_cast<unsigned>(count), static_cast<unsigned>(count)});

  // eigenvalues closer than this, relative to the largest, share an eigenspace; and an eigenspace
  // holds coordinate axes equally if it does so up to it
  constexpr double Tolerance = 1e-8;
  double scale = 0;
  for (const auto& value : values) {
    scale = std::max(scale, std::abs(value));
  }

  std::vector<bool> assigned(count, false);
  for (std::size_t first = 0; first < count; ++first) {
    if (assigned[first]) {
      continue;
    }
    std::vector<std::size_t> space;
    for (std::size_t j = first; j < count; ++j) {
      if (!assigned[j] && std::abs(values[j] - values[first]) <= Tolerance * scale) {
        space.push_back(j);
        assigned[j] = true;
      }
    }

    const auto width = static_cast<Eigen::Index>(space.size());
    Eigen::MatrixXcd basis(size, width);
    if (space.size() > 1) {
      std::complex<double> eigenvalue = 0;
      for (const auto j : space) {
        eigenvalue += values[j];
      }
      eigenvalue /= static_cast<double>(space.size());
      Eigen::MatrixXcd shifted =
          Eigen::Map<const Eigen::MatrixXcd>(operatorMatrix.data(), size, size) -
          eigenvalue * Eigen::MatrixXcd::Identity(size, size);
      const auto balancing = seissol::eigenvalues::balance(shifted);
      // (those of the smallest singular values come last)
      const auto singular = seissol::eigenvalues::rightSingularVectors(shifted);
      basis = balancing.cast<std::complex<double>>().asDiagonal() * singular.rightCols(width);
    } else {
      for (std::size_t i = 0; i < count; ++i) {
        basis(static_cast<Eigen::Index>(i), 0) = columns(i, space[0]);
      }
    }
    // the orthogonal projector onto the eigenspace, which does not depend on the basis it is
    // computed from
    const auto orthonormal = seissol::eigenvalues::orthonormalBasis(basis);
    Eigen::MatrixXcd projector = orthonormal * orthonormal.adjoint();

    for (const auto column : space) {
      const double largest = projector.diagonal().real().maxCoeff();
      Eigen::Index axis = 0;
      while (projector(axis, axis).real() < (1 - Tolerance) * largest) {
        ++axis;
      }
      const Eigen::VectorXcd vector = projector.col(axis) / std::sqrt(projector(axis, axis).real());
      for (std::size_t i = 0; i < count; ++i) {
        columns(i, column) = vector(i);
      }
      projector -= vector * vector.adjoint();
    }
  }
}
} // namespace

seissol::physics::Planarwave::Planarwave(const CellMaterialData& materialData,
                                         ConfigId config,
                                         const PlaneWaveOperator& planeWaveOperator,
                                         double phase,
                                         Eigen::Vector3d kVec,
                                         std::vector<int> varField,
                                         std::vector<std::complex<double>> ampField)
    : varField_(std::move(varField)), ampField_(std::move(ampField)), phase_(phase),
      kVec_(std::move(kVec)) {
  init(materialData, config, planeWaveOperator);
}

seissol::physics::Planarwave::Planarwave(const CellMaterialData& materialData,
                                         ConfigId config,
                                         const PlaneWaveOperator& planeWaveOperator,
                                         double phase,
                                         Eigen::Vector3d kVec)
    : phase_(phase), kVec_(std::move(kVec)) {

  if (!hasStressTensor(config)) {
    // Acoustic materials has the following wave modes:
    // P, N, N, -P
    // Here we impose the P mode
    varField_ = {0};
    ampField_ = {1.0};
  } else if (configValue(config).materialType == model::MaterialType::Poroelastic) {
    // Poroelastic materials have the following wave modes:
    //-P, -S2, -S1, -Ps, N, N, N, N, N, Ps, S1, S2, P
    // Here we impose -S1, -Ps and P
    // This order holds where the slow P wave travels, slower than the shear waves. Where it
    // diffuses instead, as it does at long wavelengths, it has no real part, as the five N have,
    // and the indices 3 to 9 hold these seven modes by their imaginary parts, the static ones
    // first; index 3 then sets up a static mode (see eigenvalues::computeEigenvalues).
    varField_ = {2, 3, 12};
    ampField_ = {1.0, 1.0, 1.0};
  } else {
    // An anelastic material has the modes of its memory variables among the N below, which decay
    // without travelling, so that P is the last of its modes
    std::size_t modes = 0;
    dispatchConfig(config,
                   [&](auto cfg) { modes = model::MaterialOf<decltype(cfg)>::NumQuantities; });
    const auto pMode = static_cast<int>(modes) - 1;
    const auto isAcoustic = materialData.local->getMuBar() <= 1e-15;
    if (isAcoustic) {
      // Acoustic materials has the following wave modes:
      // -P, N, N, N, N, N, N, N, P
      // Here we impose the P mode
      varField_ = {pMode};
      ampField_ = {1.0};
    } else {
      // Elastic materials have the following wave modes:
      // -P, -S2, -S1, N, N, N, S1, S2, P
      // Here we impose the -S2 and P mode
      varField_ = {1, pMode};
      ampField_ = {1.0, 1.0};
    }
  }
  init(materialData, config, planeWaveOperator);
}

void seissol::physics::Planarwave::init(const CellMaterialData& materialData,
                                        ConfigId config,
                                        const PlaneWaveOperator& planeWaveOperator) {
  assert(varField_.size() == ampField_.size());

  const auto operatorMatrix = planeWaveOperator(config, *materialData.local, kVec_);
  dispatchConfig(config, [&](auto cfg) {
    using Cfg = decltype(cfg);
    constexpr auto NumQuantities = model::MaterialOf<Cfg>::NumQuantities;

    std::array<std::complex<double>, NumQuantities * NumQuantities> matrix{};
    if (operatorMatrix.size() != matrix.size()) {
      logError() << "The plane wave operator has" << operatorMatrix.size() << "entries instead of"
                 << matrix.size() << ".";
    }
    std::copy(operatorMatrix.begin(), operatorMatrix.end(), matrix.begin());
    seissol::eigenvalues::Eigenpair<std::complex<double>, NumQuantities> eigendecomposition;
    seissol::eigenvalues::computeEigenvalues(matrix, eigendecomposition);
    numQuantities_ = NumQuantities;
    lambdaA_.assign(eigendecomposition.values.begin(), eigendecomposition.values.end());
    eigenvectors_.assign(eigendecomposition.vectors.begin(), eigendecomposition.vectors.end());
  });
  canonicalizeEigenvectors(operatorMatrix, lambdaA_, eigenvectors_);
}

template <typename RealT>
void seissol::physics::Planarwave::evaluateIn(
    double time,
    const std::array<double, 3>* points,
    std::size_t count,
    const CellMaterialData& /*materialData*/,
    yateto::DenseTensorView<2, RealT, unsigned>& dofsQP) const {
  dofsQP.setZero();

  const auto r = yateto::DenseTensorView<2, std::complex<double>, unsigned, true>(
      eigenvectors_.data(),
      {static_cast<unsigned>(numQuantities_), static_cast<unsigned>(numQuantities_)});
  for (unsigned v = 0; v < varField_.size(); ++v) {
    const auto omega = lambdaA_[varField_[v]];
    for (size_t i = 0; i < count; ++i) {
      // the same for all quantities
      const auto wave = std::exp(std::complex<double>(0.0, 1.0) *
                                 (omega * time - kVec_[0] * points[i][0] - kVec_[1] * points[i][1] -
                                  kVec_[2] * points[i][2] + std::complex<double>(phase_, 0)));
      for (unsigned j = 0; j < dofsQP.shape(1); ++j) {
        dofsQP(i, j) += (r(j, varField_[v]) * ampField_[v] * wave).real();
      }
    }
  }
}

seissol::physics::SuperimposedPlanarwave::SuperimposedPlanarwave(
    const CellMaterialData& materialData,
    ConfigId config,
    const PlaneWaveOperator& planeWaveOperator,
    double phase)
    : kVec_({{{M_PI, 0.0, 0.0}, {0.0, M_PI, 0.0}, {0.0, 0.0, M_PI}}}),
      pw_({Planarwave(materialData, config, planeWaveOperator, phase, kVec_.at(0)),
           Planarwave(materialData, config, planeWaveOperator, phase, kVec_.at(1)),
           Planarwave(materialData, config, planeWaveOperator, phase, kVec_.at(2))}) {}

template <typename RealT>
void seissol::physics::SuperimposedPlanarwave::evaluateIn(
    double time,
    const std::array<double, 3>* points,
    std::size_t count,
    const CellMaterialData& materialData,
    yateto::DenseTensorView<2, RealT, unsigned>& dofsQP) const {
  dofsQP.setZero();

  // a row for every point, as the planar waves fill it
  const auto pointCount = static_cast<unsigned>(count);
  const auto quantityCount = dofsQP.shape(1);

  std::vector<RealT> dofsPwVector(static_cast<std::size_t>(pointCount) * quantityCount);
  auto dofsPW = yateto::DenseTensorView<2, RealT, unsigned>(
      dofsPwVector.data(), {pointCount, quantityCount}, {0, 0}, {pointCount, quantityCount});

  for (int pw = 0; pw < 3; pw++) {
    // evaluate each planarwave
    pw_.at(pw).evaluateIn(time, points, count, materialData, dofsPW);
    // and add results together
    for (unsigned j = 0; j < dofsQP.shape(1); ++j) {
      for (size_t i = 0; i < count; ++i) {
        dofsQP(i, j) += dofsPW(i, j);
      }
    }
  }
}

seissol::physics::TravellingWave::TravellingWave(
    const CellMaterialData& materialData,
    ConfigId config,
    const PlaneWaveOperator& planeWaveOperator,
    const TravellingWaveParameters& travellingWaveParameters)
    // Set phase to 0.5*M_PI, so we have a zero at the origin
    // The wave travels in direction of kVec
    // 2*pi / magnitude(kVec) is the wave length of the wave
    : InitialFieldOf<TravellingWave, Planarwave>(materialData,
                                                 config,
                                                 planeWaveOperator,
                                                 0.5 * M_PI,
                                                 travellingWaveParameters.kVec,
                                                 travellingWaveParameters.varField,
                                                 travellingWaveParameters.ampField),
      // origin is a point on the wavefront at time zero
      origin_(travellingWaveParameters.origin) {
  logInfo() << "Impose a travelling wave as initial condition";
  logInfo() << "Origin = (" << origin_[0] << ", " << origin_[1] << ", " << origin_[2] << ")";
  logInfo() << "kVec = (" << kVec_[0] << ", " << kVec_[1] << ", " << kVec_[2] << ")";
  logInfo() << "Combine following wave modes";
  for (size_t i = 0; i < ampField_.size(); i++) {
    logInfo() << "(" << varField_[i] << ": " << ampField_[i] << ")";
  }
}

seissol::physics::AcousticTravellingWaveITM::AcousticTravellingWaveITM(
    const CellMaterialData& materialData,
    const AcousticTravellingWaveParametersITM& acousticTravellingWaveParametersItm,
    ConfigId config)
    : rho0_(materialData.local->getDensity()),
      c0_(sqrt(materialData.local->getLambdaBar() / materialData.local->getDensity())),
      k_(acousticTravellingWaveParametersItm.k),
      tITMMinus_(acousticTravellingWaveParametersItm.itmStartingTime),
      tau_(acousticTravellingWaveParametersItm.itmDuration), tITMPlus_(tITMMinus_ + tau_),
      n_(acousticTravellingWaveParametersItm.itmVelocityScalingFactor),
      stressTensor_(hasStressTensor(config)), velocityOffset_(velocityOffsetOf(config)) {
  logInfo() << "Starting Test for Acoustic Travelling Wave with ITM";

  logInfo() << "rho0 = " << rho0_;
  logInfo() << "c0 = " << c0_;

  logInfo() << "k = " << k_;

  logInfo() << "Setting up the Initial Conditions";
  init(materialData);
}

void seissol::physics::AcousticTravellingWaveITM::init(const CellMaterialData& materialData) {}

template <typename RealT>
void seissol::physics::AcousticTravellingWaveITM::evaluateIn(
    double time,
    const std::array<double, 3>* points,
    std::size_t count,
    const CellMaterialData& /*materialData*/,
    yateto::DenseTensorView<2, RealT, unsigned>& dofsQP) const {
  // transverse velocity, shear stress and memory variables (if any) stay zero
  dofsQP.setZero();
  double pressure = 0.0;
  for (size_t i = 0; i < count; ++i) {
    const auto& coordinates = points[i];
    const auto x = coordinates[0];
    const auto t = time;
    if (t <= tITMMinus_) {
      pressure = c0_ * rho0_ * std::cos(k_ * x - c0_ * k_ * t);
      setFluidStress(dofsQP, i, -pressure, stressTensor_);
      dofsQP(i, velocityOffset_) = std::cos(k_ * x - c0_ * k_ * t); // u
    } else if (t <= tITMPlus_) {
      pressure =
          -0.5 * (n_ - 1) * c0_ * rho0_ *
              std::cos(k_ * x + c0_ * k_ * n_ * t - (c0_ * k_ * n_ + c0_ * k_) * tITMMinus_) +
          0.5 * (n_ + 1) * c0_ * rho0_ *
              std::cos(k_ * x - c0_ * k_ * n_ * t + (c0_ * k_ * n_ - c0_ * k_) * tITMMinus_);
      setFluidStress(dofsQP, i, -pressure, stressTensor_);
      dofsQP(i, velocityOffset_) =
          0.5 * (n_ - 1) *
              std::cos(k_ * x + c0_ * k_ * n_ * t - (c0_ * k_ * n_ + c0_ * k_) * tITMMinus_) +
          0.5 * (n_ + 1) *
              std::cos(k_ * x - c0_ * k_ * n_ * t + (c0_ * k_ * n_ - c0_ * k_) * tITMMinus_); // u
    } else {
      pressure = -0.25 * (1 / n_) * c0_ * rho0_ *
                 ((-n_ * n_ + 1) * std::cos(k_ * x + c0_ * k_ * t - 2.0 * c0_ * k_ * tITMMinus_ -
                                            (c0_ * k_ * n_ + c0_ * k_) * tau_) +
                  (n_ * n_ - 1) * std::cos(k_ * x + c0_ * k_ * t - 2.0 * c0_ * k_ * tITMMinus_ +
                                           (c0_ * k_ * n_ - c0_ * k_) * tau_) +
                  (n_ * n_ - 2 * n_ + 1) *
                      std::cos(k_ * x - c0_ * k_ * t + (c0_ * k_ * n_ + c0_ * k_) * tau_) +
                  (-n_ * n_ - 2 * n_ - 1) *
                      std::cos(k_ * x - c0_ * k_ * t - (c0_ * k_ * n_ - c0_ * k_) * tau_));
      setFluidStress(dofsQP, i, -pressure, stressTensor_);
      dofsQP(i, velocityOffset_) =
          (-0.25 / n_) *
          ((n_ * n_ - 1) * std::cos(k_ * x + c0_ * k_ * t - 2 * c0_ * k_ * tITMMinus_ -
                                    (c0_ * k_ * n_ + c0_ * k_) * tau_) +
           (-n_ * n_ + 1) * std::cos(k_ * x + c0_ * k_ * t - 2 * c0_ * k_ * tITMMinus_ +
                                     (c0_ * k_ * n_ - c0_ * k_) * tau_) +
           (n_ * n_ - 2 * n_ + 1) *
               std::cos(k_ * x - c0_ * k_ * t + (c0_ * k_ * n_ + c0_ * k_) * tau_) +
           (-n_ * n_ - 2 * n_ - 1) *
               std::cos(k_ * x - c0_ * k_ * t - (c0_ * k_ * n_ - c0_ * k_) * tau_)); // u
    }
  }
}

template <typename RealT>
void seissol::physics::TravellingWave::evaluateIn(
    double time,
    const std::array<double, 3>* points,
    std::size_t count,
    const CellMaterialData& /*materialData*/,
    yateto::DenseTensorView<2, RealT, unsigned>& dofsQp) const {
  dofsQp.setZero();

  const auto r = yateto::DenseTensorView<2, std::complex<double>, unsigned, true>(
      eigenvectors_.data(),
      {static_cast<unsigned>(numQuantities_), static_cast<unsigned>(numQuantities_)});
  for (unsigned v = 0; v < varField_.size(); ++v) {
    const auto omega = lambdaA_[varField_[v]];
    for (size_t i = 0; i < count; ++i) {
      const auto arg =
          std::complex<double>(0.0, 1.0) * (omega * time - kVec_[0] * (points[i][0] - origin_[0]) -
                                            kVec_[1] * (points[i][1] - origin_[1]) -
                                            kVec_[2] * (points[i][2] - origin_[2]) + phase_);
      if (arg.imag() > -0.5 * M_PI && arg.imag() < 1.5 * M_PI) {
        // the same for all quantities
        const auto wave = std::exp(arg);
        for (unsigned j = 0; j < dofsQp.shape(1); ++j) {
          dofsQp(i, j) += (r(j, varField_[v]) * ampField_[v] * wave).real();
        }
      }
    }
  }
}

seissol::physics::PressureInjection::PressureInjection(
    seissol::initializer::parameters::InitializationParameters initializationParameters)
    : parameters_(std::move(initializationParameters)) {
  const auto o1 = parameters_.origin[0];
  const auto o2 = parameters_.origin[1];
  const auto o3 = parameters_.origin[2];
  const auto magnitude = parameters_.magnitude;
  const auto width = parameters_.width;
  logInfo() << "Prepare gaussian pressure perturbation with center at (" << o1 << ", " << o2 << ", "
            << o3 << "), magnitude = " << magnitude << ", width = " << width << ".";
}

template <typename RealT>
void seissol::physics::PressureInjection::evaluateIn(
    double /*time*/,
    const std::array<double, 3>* points,
    std::size_t count,
    const CellMaterialData& /*materialData*/,
    yateto::DenseTensorView<2, RealT, unsigned>& dofsQp) const {
  const auto o1 = parameters_.origin[0];
  const auto o2 = parameters_.origin[1];
  const auto o3 = parameters_.origin[2];
  const auto magnitude = parameters_.magnitude;
  const auto width = parameters_.width;

  for (size_t i = 0; i < count; ++i) {
    const auto& x = points[i];
    const auto x1 = x[0];
    const auto x2 = x[1];
    const auto x3 = x[2];
    const auto rSquared = std::pow(x1 - o1, 2) + std::pow(x2 - o2, 2) + std::pow(x3 - o3, 2);
    dofsQp(i, 0) = 0.0;                                     // sigma_xx
    dofsQp(i, 1) = 0.0;                                     // sigma_yy
    dofsQp(i, 2) = 0.0;                                     // sigma_zz
    dofsQp(i, 3) = 0.0;                                     // sigma_xy
    dofsQp(i, 4) = 0.0;                                     // sigma_yz
    dofsQp(i, 5) = 0.0;                                     // sigma_xz
    dofsQp(i, 6) = 0.0;                                     // u
    dofsQp(i, 7) = 0.0;                                     // v
    dofsQp(i, 8) = 0.0;                                     // w
    dofsQp(i, 9) = magnitude * std::exp(-width * rSquared); // p
    dofsQp(i, 10) = 0.0;                                    // u_f
    dofsQp(i, 11) = 0.0;                                    // v_f
    dofsQp(i, 12) = 0.0;                                    // w_f
  }
}

template <typename RealT>
void seissol::physics::ScholteWave::evaluateIn(
    double time,
    const std::array<double, 3>* points,
    std::size_t count,
    const CellMaterialData& materialData,
    yateto::DenseTensorView<2, RealT, unsigned>& dofsQp) const {
  const RealT omega = 2.0 * std::acos(-1);

  for (size_t i = 0; i < count; ++i) {
    const auto& x = points[i];
    const bool isAcousticPart =
        std::abs(materialData.local->getMuBar()) < std::numeric_limits<RealT>::epsilon();
    const auto x1 = x[0];
    const auto x3 = x[2];
    const auto t = time;
    if (isAcousticPart) {
      dofsQp(i, 0) = 0.35944997730200889 * std::pow(omega, 2) *
                     std::exp(-0.98901344820674908 * omega * x3) *
                     std::sin(omega * t - 1.406466352506808 * omega * x1); // sigma_xx
      dofsQp(i, 1) = 0.35944997730200889 * std::pow(omega, 2) *
                     std::exp(-0.98901344820674908 * omega * x3) *
                     std::sin(omega * t - 1.406466352506808 * omega * x1); // sigma_yy
      dofsQp(i, 2) = 0.35944997730200889 * std::pow(omega, 2) *
                     std::exp(-0.98901344820674908 * omega * x3) *
                     std::sin(omega * t - 1.406466352506808 * omega * x1); // sigma_zz
      dofsQp(i, 3) = 0;                                                    // sigma_xy
      dofsQp(i, 4) = 0;                                                    // sigma_yz
      dofsQp(i, 5) = 0;                                                    // sigma_xz
      dofsQp(i, 6) = -0.50555429848461109 * std::pow(omega, 2) *
                     std::exp(-0.98901344820674908 * omega * x3) *
                     std::sin(omega * t - 1.406466352506808 * omega * x1); // u
      dofsQp(i, 7) = 0;                                                    // v
      dofsQp(i, 8) = 0.35550086150929727 * std::pow(omega, 2) *
                     std::exp(-0.98901344820674908 * omega * x3) *
                     std::cos(omega * t - 1.406466352506808 * omega * x1); // w
    } else {
      dofsQp(i, 0) =
          -2.7820282741590652 * std::pow(omega, 2) * std::exp(0.98901344820674908 * omega * x3) *
              std::sin(omega * t - 1.406466352506808 * omega * x1) +
          3.5151973269883681 * std::pow(omega, 2) * std::exp(1.2825031256883821 * omega * x3) *
              std::sin(omega * t - 1.406466352506808 * omega * x1); // sigma_xx
      dofsQp(i, 1) = -6.6613381477509402e-16 * std::pow(omega, 2) *
                         std::exp(0.98901344820674908 * omega * x3) *
                         std::sin(omega * t - 1.406466352506808 * omega * x1) +
                     0.27315475753283058 * std::pow(omega, 2) *
                         std::exp(1.2825031256883821 * omega * x3) *
                         std::sin(omega * t - 1.406466352506808 * omega * x1); // sigma_yy
      dofsQp(i, 2) =
          2.7820282741590621 * std::pow(omega, 2) * std::exp(0.98901344820674908 * omega * x3) *
              std::sin(omega * t - 1.406466352506808 * omega * x1) -
          2.4225782968570462 * std::pow(omega, 2) * std::exp(1.2825031256883821 * omega * x3) *
              std::sin(omega * t - 1.406466352506808 * omega * x1); // sigma_zz
      dofsQp(i, 3) = 0;                                             // sigma_xy
      dofsQp(i, 4) = 0;                                             // sigma_yz
      dofsQp(i, 5) =
          -2.956295201467618 * std::pow(omega, 2) * std::exp(0.98901344820674908 * omega * x3) *
              std::cos(omega * t - 1.406466352506808 * omega * x1) +
          2.9562952014676029 * std::pow(omega, 2) * std::exp(1.2825031256883821 * omega * x3) *
              std::cos(omega * t - 1.406466352506808 * omega * x1); // sigma_xz
      dofsQp(i, 6) =
          0.98901344820675241 * std::pow(omega, 2) * std::exp(0.98901344820674908 * omega * x3) *
              std::sin(omega * t - 1.406466352506808 * omega * x1) -
          1.1525489264912381 * std::pow(omega, 2) * std::exp(1.2825031256883821 * omega * x3) *
              std::sin(omega * t - 1.406466352506808 * omega * x1); // u
      dofsQp(i, 7) = 0;                                             // v
      dofsQp(i, 8) =
          1.406466352506812 * std::pow(omega, 2) * std::exp(0.98901344820674908 * omega * x3) *
              std::cos(omega * t - 1.406466352506808 * omega * x1) -
          1.050965490997515 * std::pow(omega, 2) * std::exp(1.2825031256883821 * omega * x3) *
              std::cos(omega * t - 1.406466352506808 * omega * x1); // w
    }
  }
}

template <typename RealT>
void seissol::physics::SnellsLaw::evaluateIn(
    double time,
    const std::array<double, 3>* points,
    std::size_t count,
    const CellMaterialData& materialData,
    yateto::DenseTensorView<2, RealT, unsigned>& dofsQp) const {
  const double pi = std::acos(-1);
  const double omega = 2.0 * pi;

  for (size_t i = 0; i < count; ++i) {
    const auto& x = points[i];
    const bool isAcousticPart =
        std::abs(materialData.local->getMuBar()) < std::numeric_limits<RealT>::epsilon();

    const auto x1 = x[0];
    const auto x3 = x[2];
    const auto t = time;
    if (isAcousticPart) {
      dofsQp(i, 0) =
          1.0 * omega *
              std::sin(omega * t - omega * (0.19866933079506119 * x1 + 0.98006657784124163 * x3)) +
          0.48055591432167399 * omega *
              std::sin(omega * t -
                       omega * (0.19866933079506149 * x1 - 0.98006657784124152 * x3)); // sigma_xx
      dofsQp(i, 1) =
          1.0 * omega *
              std::sin(omega * t - omega * (0.19866933079506119 * x1 + 0.98006657784124163 * x3)) +
          0.48055591432167399 * omega *
              std::sin(omega * t -
                       omega * (0.19866933079506149 * x1 - 0.98006657784124152 * x3)); // sigma_yy
      dofsQp(i, 2) =
          1.0 * omega *
              std::sin(omega * t - omega * (0.19866933079506119 * x1 + 0.98006657784124163 * x3)) +
          0.48055591432167399 * omega *
              std::sin(omega * t -
                       omega * (0.19866933079506149 * x1 - 0.98006657784124152 * x3)); // sigma_zz
      dofsQp(i, 3) = 0;                                                                // sigma_xy
      dofsQp(i, 4) = 0;                                                                // sigma_yz
      dofsQp(i, 5) = 0;                                                                // sigma_xz
      dofsQp(i, 6) =
          -0.19866933079506119 * omega *
              std::sin(omega * t - omega * (0.19866933079506119 * x1 + 0.98006657784124163 * x3)) -
          0.095471721907895893 * omega *
              std::sin(omega * t -
                       omega * (0.19866933079506149 * x1 - 0.98006657784124152 * x3)); // u
      dofsQp(i, 7) = 0;                                                                // v
      dofsQp(i, 8) =
          -0.98006657784124163 * omega *
              std::sin(omega * t - omega * (0.19866933079506119 * x1 + 0.98006657784124163 * x3)) +
          0.47097679041061191 * omega *
              std::sin(omega * t -
                       omega * (0.19866933079506149 * x1 - 0.98006657784124152 * x3)); // w
    } else {
      dofsQp(i, 0) =
          -0.59005639909185559 * omega *
              std::sin(omega * t -
                       1.0 / 2.0 * omega * (0.39733866159012299 * x1 + 0.91767204817721759 * x3)) +
          0.55554011463785213 * omega *
              std::sin(omega * t -
                       1.0 / 3.0 * omega *
                           (0.59600799238518454 * x1 + 0.8029785009656123 * x3)); // sigma_xx
      dofsQp(i, 1) = 0.14460396298676709 * omega *
                     std::sin(omega * t -
                              1.0 / 3.0 * omega *
                                  (0.59600799238518454 * x1 + 0.8029785009656123 * x3)); // sigma_yy
      dofsQp(i, 2) =
          0.59005639909185559 * omega *
              std::sin(omega * t -
                       1.0 / 2.0 * omega * (0.39733866159012299 * x1 + 0.91767204817721759 * x3)) +
          0.89049951522981918 * omega *
              std::sin(omega * t -
                       1.0 / 3.0 * omega *
                           (0.59600799238518454 * x1 + 0.8029785009656123 * x3)); // sigma_zz
      dofsQp(i, 3) = 0;                                                           // sigma_xy
      dofsQp(i, 4) = 0;                                                           // sigma_yz
      dofsQp(i, 5) =
          -0.55363837274201066 * omega *
              std::sin(omega * t -
                       1.0 / 2.0 * omega * (0.39733866159012299 * x1 + 0.91767204817721759 * x3)) +
          0.55363837274201 * omega *
              std::sin(omega * t -
                       1.0 / 3.0 * omega *
                           (0.59600799238518454 * x1 + 0.8029785009656123 * x3)); // sigma_xz
      dofsQp(i, 6) =
          0.37125533967075403 * omega *
              std::sin(omega * t -
                       1.0 / 2.0 * omega * (0.39733866159012299 * x1 + 0.91767204817721759 * x3)) -
          0.2585553530120539 * omega *
              std::sin(omega * t - 1.0 / 3.0 * omega *
                                       (0.59600799238518454 * x1 + 0.8029785009656123 * x3)); // u
      dofsQp(i, 7) = 0;                                                                       // v
      dofsQp(i, 8) =
          -0.16074816713222639 * omega *
              std::sin(omega * t -
                       1.0 / 2.0 * omega * (0.39733866159012299 * x1 + 0.91767204817721759 * x3)) -
          0.34834162029840349 * omega *
              std::sin(omega * t - 1.0 / 3.0 * omega *
                                       (0.59600799238518454 * x1 + 0.8029785009656123 * x3)); // w
    }
  }
}

seissol::physics::Ocean::Ocean(int mode, double gravitationalAcceleration, ConfigId config)
    : mode_(mode), gravitationalAcceleration_(gravitationalAcceleration),
      stressTensor_(hasStressTensor(config)), velocityOffset_(velocityOffsetOf(config)) {
  if (mode < 0 || mode > 3) {
    throw std::runtime_error("Wave mode " + std::to_string(mode) + " is not supported.");
  }
}
template <typename RealT>
void seissol::physics::Ocean::evaluateIn(
    double time,
    const std::array<double, 3>* points,
    std::size_t count,
    const CellMaterialData& materialData,
    yateto::DenseTensorView<2, RealT, unsigned>& dofsQp) const {
  for (size_t i = 0; i < count; ++i) {
    const auto x = points[i][0];
    const auto y = points[i][1];
    const auto z = points[i][2];
    const auto t = time;

    const auto g = gravitationalAcceleration_;
    if (std::abs(g - 9.81e-3) > 10e-15) {
      logError() << "Ocean scenario only supports g=9.81e-3 currently!";
    }
    if (materialData.local->getMuBar() > 10e-15) {
      logError() << "Ocean scenario only works for acoustic material (mu = 0.0)!";
    }
    const double pi = std::acos(-1);
    const double rho = materialData.local->getDensity();

    const double lx = 10.0;    // km
    const double ly = 10.0;    // km
    const double kX = pi / lx; // 1/km
    const double kY = pi / ly; // 1/km

    constexpr auto KStars =
        std::array<double, 3>{0.4433813748841239, 1.5733628061766445, 4.713305873881573};

    // Note: Could be computed on the fly but it's better to pre-compute them with higher precision!
    constexpr auto Omegas =
        std::array<double, 3>{0.0425599572628432, 2.4523337594491745, 7.1012991617572165};

    const auto kStar = KStars[mode_];
    const auto omega = Omegas[mode_];

    const auto b = g * kStar / (omega * omega);
    constexpr auto ScalingFactor = 1;

    const auto uIdx = velocityOffset_;
    const auto vIdx = velocityOffset_ + 1;
    const auto wIdx = velocityOffset_ + 2;

    if (mode_ == 0) {
      // Gravity mode
      const auto pressure = -std::sin(kX * x) * std::sin(kY * y) * std::sin(omega * t) *
                            (std::sinh(kStar * z) + b * std::cosh(kStar * z));

      setFluidStress(dofsQp, i, ScalingFactor * pressure, stressTensor_);

      dofsQp(i, uIdx) = ScalingFactor * (kX / (omega * rho)) * std::cos(kX * x) * std::sin(kY * y) *
                        std::cos(omega * t) * (std::sinh(kStar * z) + b * std::cosh(kStar * z));
      dofsQp(i, vIdx) = ScalingFactor * (kY / (omega * rho)) * std::sin(kX * x) * std::cos(kY * y) *
                        std::cos(omega * t) * (std::sinh(kStar * z) + b * std::cosh(kStar * z));
      dofsQp(i, wIdx) = ScalingFactor * (kStar / (omega * rho)) * std::sin(kX * x) *
                        std::sin(kY * y) * std::cos(omega * t) *
                        (std::cosh(kStar * z) + b * std::sinh(kStar * z));
    } else {
      // Elastic-acoustic mode
      const auto pressure = -std::sin(kX * x) * std::sin(kY * y) * std::sin(omega * t) *
                            (std::sin(kStar * z) + b * std::cos(kStar * z));

      setFluidStress(dofsQp, i, ScalingFactor * pressure, stressTensor_);

      dofsQp(i, uIdx) = ScalingFactor * (kX / (omega * rho)) * std::cos(kX * x) * std::sin(kY * y) *
                        std::cos(omega * t) * (std::sin(kStar * z) + b * std::cos(kStar * z));
      dofsQp(i, vIdx) = ScalingFactor * (kY / (omega * rho)) * std::sin(kX * x) * std::cos(kY * y) *
                        std::cos(omega * t) * (std::sin(kStar * z) + b * std::cos(kStar * z));
      dofsQp(i, wIdx) = ScalingFactor * (kStar / (omega * rho)) * std::sin(kX * x) *
                        std::sin(kY * y) * std::cos(omega * t) *
                        (std::cos(kStar * z) - b * std::sin(kStar * z));
    }
  }
}

seissol::physics::SphericalOcean::SphericalOcean(const CellMaterialData& materialData,
                                                 const SphericalOceanParameters& parameters,
                                                 double gravitationalAcceleration,
                                                 ConfigId config)
    : center_(parameters.center), density_(materialData.local->getDensity()),
      stressTensor_(hasStressTensor(config)), velocityOffset_(velocityOffsetOf(config)) {
  const double surface = parameters.radius;
  const double bottom = surface - parameters.depth;
  const bool shell = bottom > 0 && bottom < surface;
  if (!shell) {
    logError()
        << "An ocean on a sphere needs the radius of its surface (radius) and a depth (width) "
           "that is smaller. They are"
        << parameters.radius << "and" << parameters.depth << ".";
  }
  if (!(gravitationalAcceleration > 0)) {
    logError() << "An ocean on a sphere needs gravity (GravitationalAcceleration), but it is"
               << gravitationalAcceleration << ".";
  }
  if (materialData.local->getMuBar() > 10e-15) {
    logError() << "The ocean on a sphere only works for acoustic material (mu = 0.0)!";
  }

  // Zero at the frequencies of the ocean, and negative below the lowest of them, where the fluid
  // follows the surface and P grows from the bottom to it.
  const double speed = std::sqrt(materialData.local->getLambdaBar() / density_);
  const auto surfaceCondition = [&](double frequency) {
    const double waveNumber = frequency / speed;
    const auto factors = oceanRadialFactors(waveNumber, bottom);
    const auto radial = oceanRadialFunction(factors.first, factors.second, waveNumber, surface);
    return frequency * frequency * radial.first - gravitationalAcceleration * radial.second;
  };
  // the frequencies lie farther apart than this step: the ones above the lowest are of sound that
  // runs up and down, in less time than it takes along the radius
  const double step = 0.01 * speed / surface;
  std::size_t steps = 1;
  while (surfaceCondition(static_cast<double>(steps) * step) < 0) {
    ++steps;
  }
  double lower = static_cast<double>(steps - 1) * step;
  double upper = static_cast<double>(steps) * step;
  double middle = 0.5 * (lower + upper);
  while (lower < middle && middle < upper) {
    (surfaceCondition(middle) < 0 ? lower : upper) = middle;
    middle = 0.5 * (lower + upper);
  }
  frequency_ = upper;
  waveNumber_ = frequency_ / speed;

  const auto factors = oceanRadialFactors(waveNumber_, bottom);
  const auto radial = oceanRadialFunction(factors.first, factors.second, waveNumber_, surface);
  first_ = parameters.pressure / radial.first * factors.first;
  second_ = parameters.pressure / radial.first * factors.second;

  logInfo() << "The ocean on the sphere oscillates with a period of" << 2 * M_PI / frequency_
            << "s.";
}

template <typename RealT>
void seissol::physics::SphericalOcean::evaluateIn(
    double time,
    const std::array<double, 3>* points,
    std::size_t count,
    const CellMaterialData& /*materialData*/,
    yateto::DenseTensorView<2, RealT, unsigned>& dofsQP) const {
  // the inverse of the largest value that y (3 z^2 x - x^3) has on the unit sphere
  const double scale = 16 / (3 * std::numbers::sqrt3);
  const double sine = std::sin(frequency_ * time);
  const double velocity = std::cos(frequency_ * time) / (density_ * frequency_);
  for (std::size_t i = 0; i < count; ++i) {
    const Eigen::Vector3d position = Eigen::Vector3d(points[i].data()) - center_;
    const double r = position.norm();
    const Eigen::Vector3d up = position / r;
    const double x = up.x();
    const double y = up.y();
    const double z = up.z();

    // S and r times its gradient, by the one of its polynomial on the unit sphere
    const double harmonic = scale * y * (3 * z * z - x * x) * x;
    const Eigen::Vector3d slope =
        scale * Eigen::Vector3d(3 * y * (z * z - x * x), x * (3 * z * z - x * x), 6 * x * y * z) -
        OceanDegree * harmonic * up;
    const auto [radial, radialDerivative] = oceanRadialFunction(first_, second_, waveNumber_, r);
    const Eigen::Vector3d gradient = radialDerivative * harmonic * up + radial / r * slope;

    setFluidStress(dofsQP, i, -radial * harmonic * sine, stressTensor_);
    for (std::size_t d = 0; d < 3; ++d) {
      dofsQP(i, velocityOffset_ + d) = velocity * gradient(d);
    }
  }
}

// the types of reals the configurations compute in
#define SEISSOL_FIELD_INSTANTIATE(Field, RealT)                                                    \
  template void seissol::physics::Field::evaluateIn(double,                                        \
                                                    const std::array<double, 3>*,                  \
                                                    std::size_t,                                   \
                                                    const CellMaterialData&,                       \
                                                    yateto::DenseTensorView<2, RealT, unsigned>&)  \
      const;
SEISSOL_FIELD_INSTANTIATE(Planarwave, float)
SEISSOL_FIELD_INSTANTIATE(Planarwave, double)
SEISSOL_FIELD_INSTANTIATE(SuperimposedPlanarwave, float)
SEISSOL_FIELD_INSTANTIATE(SuperimposedPlanarwave, double)
SEISSOL_FIELD_INSTANTIATE(AcousticTravellingWaveITM, float)
SEISSOL_FIELD_INSTANTIATE(AcousticTravellingWaveITM, double)
SEISSOL_FIELD_INSTANTIATE(TravellingWave, float)
SEISSOL_FIELD_INSTANTIATE(TravellingWave, double)
SEISSOL_FIELD_INSTANTIATE(PressureInjection, float)
SEISSOL_FIELD_INSTANTIATE(PressureInjection, double)
SEISSOL_FIELD_INSTANTIATE(ScholteWave, float)
SEISSOL_FIELD_INSTANTIATE(ScholteWave, double)
SEISSOL_FIELD_INSTANTIATE(SnellsLaw, float)
SEISSOL_FIELD_INSTANTIATE(SnellsLaw, double)
SEISSOL_FIELD_INSTANTIATE(Ocean, float)
SEISSOL_FIELD_INSTANTIATE(Ocean, double)
SEISSOL_FIELD_INSTANTIATE(SphericalOcean, float)
SEISSOL_FIELD_INSTANTIATE(SphericalOcean, double)
#undef SEISSOL_FIELD_INSTANTIATE
