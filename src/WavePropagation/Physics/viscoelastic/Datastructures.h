// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOELASTIC_DATASTRUCTURES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOELASTIC_DATASTRUCTURES_H_

#include "Core/Common/Constants.h"
#include "Core/Common/PreProcessorMacros.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/GivenMechanisms.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Physics/Relaxation.h"
#include "WavePropagation/Physics/elastic/Datastructures.h"
#include "WavePropagation/Physics/viscoelastic/Attenuation.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <numbers>
#include <string>
#include <unordered_map>
#include <utils/logger.h>
#include <variant>
#include <vector>

namespace seissol::model {

/**
 * An isotropic elastic solid with attenuation: a generalized Maxwell body of `MechanismsP`
 * relaxation mechanisms, each with six memory variables. initialize() fits the mechanisms (`omega`
 * [rad/s], `theta`) to the quality factors `qp` and `qs` around a central frequency; `lambda` and
 * `mu` are the moduli at this frequency before, and the unrelaxed ones afterwards.
 */
template <std::size_t MechanismsP>
struct ViscoElasticMaterial : public ElasticMaterial {
  static constexpr std::size_t NumberPerMechanism = 6;
  static constexpr std::size_t NumElasticQuantities = 9;
  static constexpr std::size_t NumQuantities =
      NumElasticQuantities + MechanismsP * NumberPerMechanism;
  static constexpr std::size_t Mechanisms = MechanismsP;
  static constexpr MaterialType Type = MaterialType::Viscoelastic;
  static inline const std::string Text = "viscoelastic-" + std::to_string(MechanismsP);
  /// The Riemann problem leaves the memory variables out: it is posed in the elastic part, with
  /// the unrelaxed moduli.
  using RiemannMaterial = ElasticMaterial;
  static inline const std::array<std::string, NumElasticQuantities> Quantities{
      "s_xx", "s_yy", "s_zz", "s_xy", "s_yz", "s_xz", "v1", "v2", "v3"};

  static constexpr auto PrimaryGroups = ElasticQuantities;
  static constexpr auto MechanismGroups = ElasticMechanismQuantities;

  /// Where the velocity components start. Everything reaching for them --
  /// energy output, point sources, initial fields -- goes through this.
  static constexpr std::size_t VelocityOffset = roleOffset(PrimaryGroups, FaceRole::Velocity);
  /// Components of the mechanical traction, i.e. the stress-like quantities
  /// dynamic rupture and plasticity operate on.
  static constexpr std::size_t TractionComponents = roleExtent(PrimaryGroups, FaceRole::Traction);

  static constexpr std::size_t Parameters = ElasticMaterial::Parameters + 4 * Mechanisms;

  static constexpr bool SupportsDR = true;
  static constexpr bool SupportsPlasticity = true;
  static constexpr bool SupportsLTS = true;
  static constexpr bool SupportsEnergy = true;

  /// The fused layout carries one anelastic block per mechanism on the
  /// quantity axis. The split layout keeps the mechanism index in a separate
  /// tensor dimension: the forward rotation still reaches a single anelastic
  /// block, because the flux solver contracts over it, but the inverse is
  /// never applied there and spans the elastic quantities alone.
  /// Whether the memory variables share the quantity axis with the elastic
  /// quantities is a property of the solver `SolverT` rather than the material.
  template <typename SolverT>
  static constexpr std::size_t RotationRepetitions = SolverT::FusedMechanisms ? Mechanisms : 1;
  template <typename SolverT>
  static constexpr std::size_t InverseRotationRepetitions =
      SolverT::FusedMechanisms ? Mechanisms : 0;
  template <typename SolverT>
  static constexpr auto RotationGroups =
      withMechanisms<RotationRepetitions<SolverT>>(PrimaryGroups, MechanismGroups);
  template <typename SolverT>
  static constexpr auto InverseRotationGroups =
      withMechanisms<InverseRotationRepetitions<SolverT>>(PrimaryGroups, MechanismGroups);

  using LocalSpecificData = std::monostate;
  using NeighborSpecificData = std::monostate;

  template <typename Cfg>
  using EnergyData = std::monostate;

  //! Relaxation frequencies
  double omega[zeroGuard(Mechanisms)]{};
  /** Entries of the source matrix (E)
   * theta[0] = -(lambda * Y_lambda + 2.0 * mu * Y_mu)
   * theta[1] = -lambda * Y_lambda
   * theta[2] = -2.0 * mu * Y_mu
   **/
  double theta[zeroGuard(Mechanisms)][3]{};
  /// The quality factors of the P and the S waves up to the transition frequency `qTransition`
  /// (Hz), and the powers of the frequency that they grow with from there on (see QualityFactor).
  /// Without them, e.g. for a material file of an elastic solid, the waves lose nothing.
  double qp{std::numeric_limits<double>::infinity()};
  double qs{std::numeric_limits<double>::infinity()};
  double qpExponent{0};
  double qsExponent{0};
  double qTransition{1};
  /// The mechanisms, if the material file gives them directly. The quality factors do not count
  /// then, and the file need not have them.
  physics::GivenMechanisms<Mechanisms, 2> mechanisms;

  static const std::unordered_map<std::string, double ViscoElasticMaterial::*> ParameterMap;
  /// The parameters that a material file may leave out, at their defaults then.
  static const std::unordered_map<std::string, double ViscoElasticMaterial::*> OptionalParameterMap;

  ViscoElasticMaterial() = default;
  /// The values are rho, mu and lambda and, for each mechanism, omega and the three entries of
  /// theta, i.e. those of a material after initialize(); the quality factors are not known then.
  explicit ViscoElasticMaterial(const std::vector<double>& materialValues)
      : ElasticMaterial(materialValues) {
    for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
      this->omega[mech] = materialValues.at(3 + 4 * mech);
      for (std::size_t i = 0; i < 3; ++i) {
        this->theta[mech][i] = materialValues.at(4 + i + 4 * mech);
      }
    }
    // The values contain neither Qp nor Qs, so we set these to NaN.
    qp = std::numeric_limits<double>::signaling_NaN();
    qs = std::numeric_limits<double>::signaling_NaN();
  }

  explicit ViscoElasticMaterial(const ElasticMaterial& elastic) : ElasticMaterial(elastic) {}
  explicit ViscoElasticMaterial(const AcousticMaterial& acoustic) : ElasticMaterial(acoustic) {}

  ~ViscoElasticMaterial() override = default;

  /// The material of a cell from the samples of its material at the quadrature points of the
  /// cell: `sample(i)` at the point i, of the weight `weights[i]` (on the reference tetrahedron,
  /// whose volume is 1/6). The elastic material averaged as an elastic one, with the means of the
  /// quality factors, their exponents and transition frequencies, and of what the material file
  /// gives of the mechanisms.
  static ViscoElasticMaterial
      averaged(const std::vector<double>& weights,
               const std::function<const ViscoElasticMaterial&(std::size_t)>& sample) {
    const auto base = ElasticMaterial::averaged(
        weights, [&sample](std::size_t point) -> const ElasticMaterial& { return sample(point); });

    const auto mean = [&](const auto& valueOf) {
      double sum = 0.0;
      for (std::size_t point = 0; point < weights.size(); ++point) {
        sum += valueOf(sample(point)) * (6.0 * weights[point]);
      }
      return sum;
    };
    auto result = ViscoElasticMaterial(base);
    for (const auto member : {&ViscoElasticMaterial::qp,
                              &ViscoElasticMaterial::qs,
                              &ViscoElasticMaterial::qpExponent,
                              &ViscoElasticMaterial::qsExponent,
                              &ViscoElasticMaterial::qTransition}) {
      result.*member = mean([&](const auto& material) { return material.*member; });
    }
    for (std::size_t i = 0; i < result.mechanisms.values.size(); ++i) {
      result.mechanisms.values[i] =
          mean([&](const auto& material) { return material.mechanisms.values[i]; });
    }
    return result;
  }

  /**
   * Modulus defect of relaxation mechanism `mech`, i.e. the stiffness of the
   * spring in that Maxwell branch.
   *
   * fitAttenuation keeps varP/varMu/alpha/beta as locals and stores only theta,
   * but the defects are exactly recoverable:
   *   theta[0] = -(dLambda + 2 dMu),  theta[1] = -dLambda,  theta[2] = -2 dMu
   * These are accessors rather than stored fields on purpose -- the material has
   * two construction paths (easi + fitAttenuation, and the legacy vector
   * constructor that reads theta directly), and both populate theta.
   */
  [[nodiscard]] double getDeltaLambda(std::size_t mech) const { return -theta[mech][1]; }
  [[nodiscard]] double getDeltaMu(std::size_t mech) const { return -0.5 * theta[mech][2]; }
  /// Bulk modulus defect, dLambda + 2/3 dMu.
  [[nodiscard]] double getDeltaBulk(std::size_t mech) const {
    return -theta[mech][1] - theta[mech][2] / 3.0;
  }

  /// lambda/mu are the *unrelaxed* moduli once fitAttenuation has run.
  [[nodiscard]] double getLambdaUnrelaxed() const { return lambda; }
  [[nodiscard]] double getMuUnrelaxed() const { return mu; }

  [[nodiscard]] double getLambdaRelaxed() const {
    double result = lambda;
    for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
      result -= getDeltaLambda(mech);
    }
    return result;
  }
  [[nodiscard]] double getMuRelaxed() const {
    double result = mu;
    for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
      result -= getDeltaMu(mech);
    }
    return result;
  }
  [[nodiscard]] double getBulkRelaxed() const {
    return getLambdaRelaxed() + 2.0 / 3.0 * getMuRelaxed();
  }

  /**
   * Whether the fitted mechanisms form a physically admissible generalized
   * Maxwell body: no branch stiffness with a negative eigenvalue, and the relaxed
   * moduli still positive.
   *
   * The fits of the P and the S waves have no negative coefficients, but they
   * know nothing of each other: the compression, which takes what the P waves
   * lose beyond their shear, can gain energy. Such a fit reproduces the target Q
   * but is thermodynamically inconsistent, and the energy output would report a
   * negative viscous dissipation.
   */
  [[nodiscard]] bool attenuationWellPosed() const {
    // a fluid has no shear modulus, and hence none that relaxes
    const bool solid = mu != 0.0;
    for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
      if ((solid && getDeltaMu(mech) < 0) || getDeltaBulk(mech) < 0 || omega[mech] <= 0) {
        return false;
      }
      // theta[0] must be the sum of the other two; a violation means theta was
      // not produced by the documented parametrization at all
      if (std::abs(theta[mech][0] - (theta[mech][1] + theta[mech][2])) >
          1e-10 * std::max(1.0, std::abs(theta[mech][0]))) {
        return false;
      }
    }
    return (!solid || getMuRelaxed() > 0) && getBulkRelaxed() > 0;
  }

  [[nodiscard]] physics::QualityFactor qualityFactorP() const {
    return {.quality = qp, .exponent = qpExponent, .transition = qTransition};
  }
  [[nodiscard]] physics::QualityFactor qualityFactorS() const {
    return {.quality = qs, .exponent = qsExponent, .transition = qTransition};
  }

  /// The P waves and, in a solid, the S waves, once the attenuation has been fitted.
  [[nodiscard]] std::vector<physics::AttenuatedWaves> attenuatedWaves() const {
    std::vector<physics::AttenuatedWaves> waves{{.relaxation = {}, .target = qualityFactorP()}};
    if (mu != 0.0) {
      waves.push_back({.relaxation = {}, .target = qualityFactorS()});
    }
    for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
      const std::array<double, 2> coefficients{-theta[mech][0] / (lambda + 2 * mu),
                                               getDeltaMu(mech) / mu};
      for (std::size_t kind = 0; kind < waves.size(); ++kind) {
        waves[kind].relaxation.frequencies.push_back(omega[mech]);
        waves[kind].relaxation.coefficients.push_back(coefficients[kind]);
      }
    }
    return waves;
  }

  /// The quality factor of the P waves for which a compression loses nothing: a P wave loses
  /// (lambda + 2 mu) / Qp, of which the shear in it takes 4/3 mu / Qs. From there on, the
  /// compression would gain energy. (for the moduli at the central frequency, i.e. before the fit)
  [[nodiscard]] double losslessCompressionQp() const { return losslessCompressionQp(qs); }
  /// The same, at a frequency for which the S waves have the quality factor `qualityS`.
  [[nodiscard]] double losslessCompressionQp(double qualityS) const {
    return mu == 0.0 ? std::numeric_limits<double>::infinity()
                     : 0.75 * (lambda + 2 * mu) / mu * qualityS;
  }

  [[nodiscard]] MaterialType getMaterialType() const override { return Type; }

  [[nodiscard]] double maximumTimestep() const override { return mechanisms.maximumTimestep(); }

  void initialize(const initializer::parameters::WavePropagationParameters& parameters) override {
    // the largest Qp / Qs with which a compression loses energy
    [[maybe_unused]] const double losslessRatio = losslessCompressionQp(1.0);
    physics::fitAttenuation<Mechanisms>(*this, parameters.freqCentral, parameters.freqRatio);

    if constexpr (Mechanisms > 0) {
      if (!attenuationWellPosed()) {
        // initialize() runs per cell, and from an OpenMP loop -- warn once
        static std::atomic<bool> warned{false};
        if (!warned.exchange(true)) {
          logWarning() << "At least one relaxation mechanism of a material is not positive"
                       << "definite, or its relaxed moduli are not positive. The waves may still"
                       << "attenuate as wanted, but this is thermodynamically inconsistent:"
                       << "the reported viscous dissipation can become negative. Further"
                       << "occurrences are not reported.";
          // where in the band Qp is the largest compared to Qs
          const auto ratioAt = [&](double omega) {
            return qualityFactorP().at(omega) / qualityFactorS().at(omega);
          };
          const auto ends = physics::FrequencyBand{.central = parameters.freqCentral,
                                                   .ratio = parameters.freqRatio}
                                .frequencies(2);
          const double omega = ratioAt(ends[1]) > ratioAt(ends[0]) ? ends[1] : ends[0];
          if (mechanisms.given()) {
            logWarning() << "For the mechanisms in a material file, no coefficient can be negative,"
                         << "the ones of the same waves have to add up to less than 1, and a"
                         << "compression loses energy if Yp >= 4/3 (vs/vp)^2 Ys for each of them.";
          } else if (ratioAt(omega) > 0.9 * losslessRatio) {
            const double qsThere = qualityFactorS().at(omega);
            logWarning() << "Here, Qp =" << qualityFactorP().at(omega)
                         << "is too large for Qs =" << qsThere << "at"
                         << omega / (2 * std::numbers::pi)
                         << "Hz, since a compression gains energy from Qp = 3/4 (vp/vs)^2 Qs ="
                         << losslessRatio * qsThere << "on. Stay some percent below that.";
          } else {
            logWarning() << "Consider a different central frequency or frequency ratio, or smaller"
                         << "exponents of the quality factors if there are any.";
          }
        }
      }
    }
  }
};

template <std::size_t N>
inline const std::unordered_map<std::string, double ViscoElasticMaterial<N>::*>
    ViscoElasticMaterial<N>::ParameterMap{{"rho", &ViscoElasticMaterial<N>::rho},
                                          {"lambda", &ViscoElasticMaterial<N>::lambda},
                                          {"mu", &ViscoElasticMaterial<N>::mu},
                                          {"Qp", &ViscoElasticMaterial<N>::qp},
                                          {"Qs", &ViscoElasticMaterial<N>::qs}};

template <std::size_t N>
inline const std::unordered_map<std::string, double ViscoElasticMaterial<N>::*>
    ViscoElasticMaterial<N>::OptionalParameterMap{
        {"Qp_exponent", &ViscoElasticMaterial<N>::qpExponent},
        {"Qs_exponent", &ViscoElasticMaterial<N>::qsExponent},
        {"Q_transition_frequency", &ViscoElasticMaterial<N>::qTransition}};

template <std::size_t Mechanisms>
struct MaterialTypeSelector<MaterialType::Viscoelastic, Mechanisms> {
  using Type = ViscoElasticMaterial<Mechanisms>;
};

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOELASTIC_DATASTRUCTURES_H_
