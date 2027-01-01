// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_INITIALCONDITIONS_PHYSICS_SCENARIO_SCENARIOS_H_
#define SEISSOL_SRC_FEATURES_INITIALCONDITIONS_PHYSICS_SCENARIO_SCENARIOS_H_

#include "Core/Common/ConfigRegistry.h"
#include "Features/InitialConditions/InitializationParameters.h"
#include "Features/InitialConditions/Physics/Scenario/Parameters.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/InitialField.h"

#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <vector>

namespace seissol::physics {

/// A Gaussian perturbation of the pore pressure in a poroelastic medium at rest. It is not a
/// solution of the equations: it stays the same at all times.
class PressureInjection : public InitialFieldOf<PressureInjection> {
  public:
  explicit PressureInjection(
      seissol::initializer::parameters::InitializationParameters initializationParameters);

  template <typename RealT>
  void evaluateIn(double time,
                  const std::array<double, 3>* points,
                  std::size_t count,
                  const CellMaterialData& materialData,
                  yateto::DenseTensorView<2, RealT, unsigned>& dofsQP) const;

  private:
  seissol::initializer::parameters::InitializationParameters parameters_;
};

/**
 * A planar wave with the wave vector `kVec`, a sum of wave modes: `varField` are their numbers and
 * `ampField` their amplitudes. The modes are the eigenvectors of the plane wave operator, by
 * increasing eigenvalues, so that the ones travelling along `kVec` come last. The wave is a
 * solution for the material that it is set up with, wherever it is evaluated.
 */
class Planarwave : public InitialFieldOf<Planarwave> {
  public:
  // Choose phase in [0, 2*pi]; the wave is set up for the material of the configuration `config`,
  // from the plane wave operator `planeWaveOperator` gives
  Planarwave(const CellMaterialData& materialData,
             ConfigId config,
             const PlaneWaveOperator& planeWaveOperator,
             double phase,
             Eigen::Vector3d kVec,
             std::vector<int> varField,
             std::vector<std::complex<double>> ampField);
  Planarwave(const CellMaterialData& materialData,
             ConfigId config,
             const PlaneWaveOperator& planeWaveOperator,
             double phase = 0.0,
             Eigen::Vector3d kVec = {M_PI, M_PI, M_PI});

  template <typename RealT>
  void evaluateIn(double time,
                  const std::array<double, 3>* points,
                  std::size_t count,
                  const CellMaterialData& materialData,
                  yateto::DenseTensorView<2, RealT, unsigned>& dofsQP) const;

  protected:
  std::vector<int> varField_;
  std::vector<std::complex<double>> ampField_;
  double phase_;
  Eigen::Vector3d kVec_;
  // the quantities of the material, and the eigenvalues and eigenvectors of the plane wave
  // operator for them
  std::size_t numQuantities_{};
  std::vector<std::complex<double>> lambdaA_;
  std::vector<std::complex<double>> eigenvectors_;

  private:
  void init(const CellMaterialData& materialData,
            ConfigId config,
            const PlaneWaveOperator& planeWaveOperator);
};

/// The sum of three planar waves along the x, y and z axis, each with the wavelength 2.
class SuperimposedPlanarwave : public InitialFieldOf<SuperimposedPlanarwave> {
  public:
  //! Choose phase in [0, 2*pi]
  SuperimposedPlanarwave(const CellMaterialData& materialData,
                         ConfigId config,
                         const PlaneWaveOperator& planeWaveOperator,
                         double phase = 0.0);

  template <typename RealT>
  void evaluateIn(double time,
                  const std::array<double, 3>* points,
                  std::size_t count,
                  const CellMaterialData& materialData,
                  yateto::DenseTensorView<2, RealT, unsigned>& dofsQP) const;

  private:
  std::array<Eigen::Vector3d, 3> kVec_;
  std::array<Planarwave, 3> pw_;
};

/// One period of a planar wave, and zero elsewhere: a pulse that travels along kVec or against it,
/// as its wave modes do.
class TravellingWave : public InitialFieldOf<TravellingWave, Planarwave> {
  public:
  TravellingWave(const CellMaterialData& materialData,
                 ConfigId config,
                 const PlaneWaveOperator& planeWaveOperator,
                 const TravellingWaveParameters& travellingWaveParameters);

  template <typename RealT>
  void evaluateIn(double time,
                  const std::array<double, 3>* points,
                  std::size_t count,
                  const CellMaterialData& materialData,
                  yateto::DenseTensorView<2, RealT, unsigned>& dofsQP) const;

  private:
  Eigen::Vector3d origin_;
};

/// A plane wave in a fluid, travelling in x-direction through an instantaneous time mirror; it is
/// written in the quantities of the configuration `config`, the elastic or the acoustic ones
class AcousticTravellingWaveITM : public InitialFieldOf<AcousticTravellingWaveITM> {
  public:
  AcousticTravellingWaveITM(
      const CellMaterialData& materialData,
      const AcousticTravellingWaveParametersITM& acousticTravellingWaveParametersITM,
      ConfigId config);
  template <typename RealT>
  void evaluateIn(double time,
                  const std::array<double, 3>* points,
                  std::size_t count,
                  const CellMaterialData& materialData,
                  yateto::DenseTensorView<2, RealT, unsigned>& dofsQP) const;

  private:
  void init(const CellMaterialData& materialData);
  double rho0_;
  double c0_;
  double k_;
  double tITMMinus_;
  double tau_;
  double tITMPlus_;
  double n_;
  // whether the material of the configuration has a stress tensor (and not a single isotropic
  // stress, the pressure), and the index of its first velocity
  bool stressTensor_;
  std::size_t velocityOffset_;
};

/// A Scholte wave of 1 Hz, which travels in x-direction along the interface z = 0 between a solid
/// (z < 0) and a fluid (z > 0). It is a solution for one pair of materials only: all parameters
/// (rho, lambda, and mu in the solid) are one.
class ScholteWave : public InitialFieldOf<ScholteWave> {
  public:
  ScholteWave() = default;
  template <typename RealT>
  void evaluateIn(double time,
                  const std::array<double, 3>* points,
                  std::size_t count,
                  const CellMaterialData& materialData,
                  yateto::DenseTensorView<2, RealT, unsigned>& dofsQP) const;
};
/// A plane wave of 1 Hz in a fluid (z < 0) that meets the interface z = 0 to a solid (z > 0), with
/// an angle of incidence of 0.2 rad, and the waves that are reflected and transmitted there. It is
/// a solution for one pair of materials only: all parameters are one, but for mu = 4 in the solid.
class SnellsLaw : public InitialFieldOf<SnellsLaw> {
  public:
  SnellsLaw() = default;
  template <typename RealT>
  void evaluateIn(double time,
                  const std::array<double, 3>* points,
                  std::size_t count,
                  const CellMaterialData& materialData,
                  yateto::DenseTensorView<2, RealT, unsigned>& dofsQP) const;
};
/**
 * A standing wave under gravity in an ocean of 10 km x 10 km, 1 km deep and with its surface in the
 * plane z = 0, in the units km and s: the gravity mode (0) or one of two acoustic modes (1, 2). It
 * is a solution for a fluid with the wave speed 1.5 km/s.
 *
 * From
 * Abrahams, L. S., Krenz, L., Dunham, E. M., & Gabriel, A. A. (2019, December).
 * Verification of a 3D fully-coupled earthquake and tsunami model.
 * In AGU Fall Meeting Abstracts (Vol. 2019, pp. NH43F-1000).
 * A 3D extension of the 2D scenario in
 * Lotto, G. C., & Dunham, E. M. (2015).
 * High-order finite difference modeling of tsunami generation in a compressible ocean from offshore
 * earthquakes. Computational Geosciences, 19(2), 327-340.
 */
class Ocean : public InitialFieldOf<Ocean> {
  private:
  int mode_;
  double gravitationalAcceleration_;
  // whether the material of the configuration has a stress tensor (and not a single isotropic
  // stress, the pressure), and the index of its first velocity
  bool stressTensor_;
  std::size_t velocityOffset_;

  public:
  Ocean(int mode, double gravitationalAcceleration, ConfigId config);
  template <typename RealT>
  void evaluateIn(double time,
                  const std::array<double, 3>* points,
                  std::size_t count,
                  const CellMaterialData& materialData,
                  yateto::DenseTensorView<2, RealT, unsigned>& dofsQP) const;
};

/**
 * A free oscillation of an ocean on a rigid sphere, under a surface with gravity: what `Ocean` is
 * in a box, below a curved surface, at which gravity points to the center. With r the distance from
 * the center, in a fluid of the density rho and the speed of sound c, the stress and the velocity
 *
 *   sigma = -P(r) S sin(omega t),   v = grad(P S) cos(omega t) / (rho omega)
 *
 * solve the wave equation for a spherical harmonic S of degree four and a P that solves
 *
 *   P'' + 2 P' / r + (omega^2 / c^2 - 20 / r^2) P = 0,
 *
 * i.e. is made of the two spherical Bessel functions of order four. No fluid flows through the
 * bottom of the ocean, P' = 0 there; and the surface, which moves with the fluid, has the pressure
 * rho g of its displacement, omega^2 P = g P' there. The lowest omega that allows for both is the
 * one of the gravity mode.
 *
 * S = y (3 z^2 x - x^3) / r^4, scaled to one at its largest, is of order three about the axis y.
 * Nothing flows through the meridians at 30 degrees on either side of the plane x = 0 nor along
 * those at the latitudes of 30 degrees on either side of the plane y = 0. So the part of the ocean
 * in between, whose surface has its middle on the axis z, oscillates like this between rigid walls.
 */
class SphericalOcean : public InitialFieldOf<SphericalOcean> {
  private:
  Eigen::Vector3d center_;
  double density_;
  double frequency_{};
  double waveNumber_{};
  // P = first j(k r) + second y(k r), with the spherical Bessel functions of order four
  double first_{};
  double second_{};
  // see Ocean
  bool stressTensor_;
  std::size_t velocityOffset_;

  public:
  SphericalOcean(const CellMaterialData& materialData,
                 const SphericalOceanParameters& parameters,
                 double gravitationalAcceleration,
                 ConfigId config);

  /// omega
  [[nodiscard]] double frequency() const { return frequency_; }

  template <typename RealT>
  void evaluateIn(double time,
                  const std::array<double, 3>* points,
                  std::size_t count,
                  const CellMaterialData& materialData,
                  yateto::DenseTensorView<2, RealT, unsigned>& dofsQP) const;
};

} // namespace seissol::physics

#endif // SEISSOL_SRC_FEATURES_INITIALCONDITIONS_PHYSICS_SCENARIO_SCENARIOS_H_
