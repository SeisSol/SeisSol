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
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Physics/elastic/Datastructures.h"
#include "WavePropagation/Physics/viscoelastic/Attenuation.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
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
  double qp{};
  double qs{};

  static const std::unordered_map<std::string, double ViscoElasticMaterial::*> ParameterMap;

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
  /// whose volume is 1/6). The elastic material averaged as an
  /// elastic one, with the mean quality factors.
  static ViscoElasticMaterial
      averaged(const std::vector<double>& weights,
               const std::function<const ViscoElasticMaterial&(std::size_t)>& sample) {
    double qpMean = 0.0;
    double qsMean = 0.0;
    for (std::size_t point = 0; point < weights.size(); ++point) {
      const double weight = 6.0 * weights[point];
      const auto& material = sample(point);
      qpMean += material.qp * weight;
      qsMean += material.qs * weight;
    }

    const auto base = ElasticMaterial::averaged(
        weights, [&sample](std::size_t point) -> const ElasticMaterial& { return sample(point); });

    auto result = ViscoElasticMaterial(base);
    result.qp = qpMean;
    result.qs = qsMean;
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
   * Maxwell body: every branch stiffness positive definite, and the relaxed
   * moduli still positive.
   *
   * alpha/beta in fitAttenuation come out of a least-squares solve and are not
   * sign-constrained, so a poor Q/frequency-band combination can produce a fit
   * that reproduces the target Q but is thermodynamically inconsistent. The
   * energy output would then report a negative viscous dissipation.
   */
  [[nodiscard]] bool attenuationWellPosed() const {
    // a fluid has no shear modulus, and hence none that relaxes
    const bool solid = mu != 0.0;
    for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
      if ((solid && getDeltaMu(mech) <= 0) || getDeltaBulk(mech) <= 0 || omega[mech] <= 0) {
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

  /// The quality factor of the P waves for which a compression loses nothing: a P wave loses
  /// (lambda + 2 mu) / Qp, of which the shear in it takes 4/3 mu / Qs. From there on, the
  /// compression would gain energy. (for the moduli at the central frequency, i.e. before the fit)
  [[nodiscard]] double losslessCompressionQp() const {
    return mu == 0.0 ? std::numeric_limits<double>::infinity() : 0.75 * (lambda + 2 * mu) / mu * qs;
  }

  [[nodiscard]] MaterialType getMaterialType() const override { return Type; }

  void initialize(const initializer::parameters::WavePropagationParameters& parameters) override {
    if (!parameters.attenuation) {
      qp = std::numeric_limits<double>::infinity();
      qs = std::numeric_limits<double>::infinity();
    }
    [[maybe_unused]] const double qpLimit = losslessCompressionQp();
    physics::fitAttenuation<Mechanisms>(*this, parameters.freqCentral, parameters.freqRatio);

    if constexpr (Mechanisms > 0) {
      if (parameters.attenuation && !attenuationWellPosed()) {
        // initialize() runs per cell, and from an OpenMP loop -- warn once
        static std::atomic<bool> warned{false};
        if (!warned.exchange(true)) {
          logWarning() << "The attenuation fit produced at least one mechanism that is not"
                       << "positive definite, or non-positive relaxed moduli. The fit may still"
                       << "reproduce the target Q, but it is thermodynamically inconsistent:"
                       << "the reported viscous dissipation can become negative. Further"
                       << "occurrences are not reported.";
          if (qp > 0.9 * qpLimit) {
            logWarning() << "Here, Qp =" << qp << "is too large for Qs =" << qs
                         << "since a compression gains energy from Qp = 3/4 (vp/vs)^2 Qs ="
                         << qpLimit << "on. Stay some percent below that.";
          } else {
            logWarning() << "Consider a different central frequency or frequency ratio.";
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

template <std::size_t Mechanisms>
struct MaterialTypeSelector<MaterialType::Viscoelastic, Mechanisms> {
  using Type = ViscoElasticMaterial<Mechanisms>;
};

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOELASTIC_DATASTRUCTURES_H_
