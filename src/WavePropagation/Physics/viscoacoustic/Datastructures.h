// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOACOUSTIC_DATASTRUCTURES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOACOUSTIC_DATASTRUCTURES_H_

#include "Core/Common/Constants.h"
#include "Core/Common/PreProcessorMacros.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/GivenMechanisms.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Physics/Relaxation.h"
#include "WavePropagation/Physics/acoustic/Datastructures.h"
#include "WavePropagation/Physics/viscoacoustic/Attenuation.h"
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

// TODO: unify by solver class
/// A fluid with attenuation: the counterpart of ViscoElasticMaterial, with one memory variable for
/// each of the `MechanismsP` relaxation mechanisms, and only the quality factor `qp`.
template <std::size_t MechanismsP>
struct ViscoAcousticMaterial : public AcousticMaterial {
  static constexpr std::size_t NumberPerMechanism = 1;
  static constexpr std::size_t NumElasticQuantities = 4;
  static constexpr std::size_t NumQuantities =
      NumElasticQuantities + MechanismsP * NumberPerMechanism;
  static constexpr std::size_t Mechanisms = MechanismsP;
  static constexpr MaterialType Type = MaterialType::Viscoacoustic;
  static inline const std::string Text = "viscoacoustic-" + std::to_string(MechanismsP);
  /// The Riemann problem leaves the memory variables out: it is posed in the acoustic part.
  using RiemannMaterial = AcousticMaterial;
  static inline const std::array<std::string, NumElasticQuantities> Quantities{
      "pprime", "v1", "v2", "v3"};

  static constexpr auto PrimaryGroups = AcousticQuantities;
  static constexpr auto MechanismGroups = AcousticMechanismQuantities;

  /// Where the velocity components start. Everything reaching for them --
  /// energy output, point sources, initial fields -- goes through this.
  static constexpr std::size_t VelocityOffset = roleOffset(PrimaryGroups, FaceRole::Velocity);
  /// Components of the mechanical traction, i.e. the stress-like quantities
  /// dynamic rupture and plasticity operate on.
  static constexpr std::size_t TractionComponents = roleExtent(PrimaryGroups, FaceRole::Traction);

  static constexpr std::size_t Parameters = AcousticMaterial::Parameters + 2 * Mechanisms;

  static constexpr bool SupportsDR = false;
  static constexpr bool SupportsPlasticity = false;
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
   * theta[0] = -lambda * Y_lambda
   **/
  double theta[zeroGuard(Mechanisms)][1]{};
  /// The quality factor up to the transition frequency `qTransition` (Hz), and the power of the
  /// frequency that it grows with from there on (see QualityFactor). Without it, e.g. for a
  /// material file of an acoustic fluid, the waves lose nothing.
  double qp{std::numeric_limits<double>::infinity()};
  double qpExponent{0};
  double qTransition{1};
  /// The mechanisms, if the material file gives them directly. The quality factor does not count
  /// then, and the file need not have it.
  physics::GivenMechanisms<Mechanisms, 1> mechanisms;

  static const std::unordered_map<std::string, double ViscoAcousticMaterial::*> ParameterMap;
  /// The parameters that a material file may leave out, at their defaults then.
  static const std::unordered_map<std::string, double ViscoAcousticMaterial::*>
      OptionalParameterMap;

  ViscoAcousticMaterial() = default;
  /// The values are rho and lambda and, for each mechanism, omega and theta, i.e. those of a
  /// material after initialize(); the quality factor is not known then.
  explicit ViscoAcousticMaterial(const std::vector<double>& materialValues)
      : AcousticMaterial(materialValues) {
    for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
      this->omega[mech] = materialValues.at(2 + 2 * mech);
      this->theta[mech][0] = materialValues.at(3 + 2 * mech);
    }
    // The values do not contain Qp, so we set it to NaN.
    qp = std::numeric_limits<double>::signaling_NaN();
  }

  explicit ViscoAcousticMaterial(const AcousticMaterial& acoustic) : AcousticMaterial(acoustic) {}

  ~ViscoAcousticMaterial() override = default;

  /// The material of a cell from the samples of its material at the quadrature points of the
  /// cell: `sample(i)` at the point i, of the weight `weights[i]` (on the reference tetrahedron,
  /// whose volume is 1/6). The acoustic material averaged as an acoustic one, with the means of
  /// the quality factor, its exponent and its transition frequency, and of what the material file
  /// gives of the mechanisms.
  static ViscoAcousticMaterial
      averaged(const std::vector<double>& weights,
               const std::function<const ViscoAcousticMaterial&(std::size_t)>& sample) {
    const auto base = AcousticMaterial::averaged(
        weights, [&sample](std::size_t point) -> const AcousticMaterial& { return sample(point); });

    const auto mean = [&](const auto& valueOf) {
      double sum = 0.0;
      for (std::size_t point = 0; point < weights.size(); ++point) {
        sum += valueOf(sample(point)) * (6.0 * weights[point]);
      }
      return sum;
    };
    auto result = ViscoAcousticMaterial(base);
    for (const auto member : {&ViscoAcousticMaterial::qp,
                              &ViscoAcousticMaterial::qpExponent,
                              &ViscoAcousticMaterial::qTransition}) {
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
   * fitAttenuation keeps varP/alpha as locals and stores only theta,
   * but the defects are exactly recoverable:
   *   theta[0] = -dLambda
   * These are accessors rather than stored fields on purpose -- the material has
   * two construction paths (easi + fitAttenuation, and the legacy vector
   * constructor that reads theta directly), and both populate theta.
   */
  [[nodiscard]] double getDeltaLambda(std::size_t mech) const { return -theta[mech][0]; }
  /// Bulk modulus defect. An acoustic material has no shear modulus, so lambda
  /// is the bulk modulus and the two defects coincide.
  [[nodiscard]] double getDeltaBulk(std::size_t mech) const { return getDeltaLambda(mech); }

  /// lambda is the *unrelaxed* modulus once fitAttenuation has run.
  [[nodiscard]] double getLambdaUnrelaxed() const { return lambda; }

  [[nodiscard]] double getLambdaRelaxed() const {
    double result = lambda;
    for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
      result -= getDeltaLambda(mech);
    }
    return result;
  }
  [[nodiscard]] double getBulkRelaxed() const { return getLambdaRelaxed(); }

  /**
   * Whether the fitted mechanisms form a physically admissible generalized
   * Maxwell body: no branch stiffness with a negative eigenvalue, and the relaxed
   * moduli still positive.
   *
   * The fit has no negative coefficients, but it does not bound their sum: with
   * a very small quality factor, the mechanisms can take more than the whole
   * modulus.
   */
  [[nodiscard]] bool attenuationWellPosed() const {
    for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
      if (getDeltaBulk(mech) < 0 || omega[mech] <= 0) {
        return false;
      }
    }
    return getBulkRelaxed() > 0;
  }

  [[nodiscard]] physics::QualityFactor qualityFactorP() const {
    return {.quality = qp, .exponent = qpExponent, .transition = qTransition};
  }

  /// The pressure waves, once the attenuation has been fitted.
  [[nodiscard]] std::vector<physics::AttenuatedWaves> attenuatedWaves() const {
    physics::AttenuatedWaves waves{.relaxation = {}, .target = qualityFactorP()};
    for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
      waves.relaxation.frequencies.push_back(omega[mech]);
      waves.relaxation.coefficients.push_back(getDeltaLambda(mech) / lambda);
    }
    return {waves};
  }

  [[nodiscard]] MaterialType getMaterialType() const override { return Type; }

  [[nodiscard]] double maximumTimestep() const override { return mechanisms.maximumTimestep(); }

  void initialize(const initializer::parameters::WavePropagationParameters& parameters) override {
    physics::fitAttenuation<Mechanisms>(*this, parameters.freqCentral, parameters.freqRatio);

    if constexpr (Mechanisms > 0) {
      if (!attenuationWellPosed()) {
        // initialize() runs per cell, and from an OpenMP loop -- warn once
        static std::atomic<bool> warned{false};
        if (!warned.exchange(true)) {
          logWarning() << "At least one relaxation mechanism of a material is not positive"
                       << "definite, or its relaxed moduli are not positive. The waves may still"
                       << "attenuate as wanted, but this is thermodynamically inconsistent:"
                       << "the reported viscous dissipation can become negative. Consider a"
                       << "different central frequency or frequency ratio, or a smaller exponent of"
                       << "the quality factor if there is one; or, for mechanisms in the material"
                       << "file, coefficients that are not negative and add up to less than 1."
                       << "Further occurrences are not reported.";
        }
      }
    }
  }
};

template <std::size_t N>
inline const std::unordered_map<std::string, double ViscoAcousticMaterial<N>::*>
    ViscoAcousticMaterial<N>::ParameterMap{{"rho", &ViscoAcousticMaterial<N>::rho},
                                           {"lambda", &ViscoAcousticMaterial<N>::lambda},
                                           {"Qp", &ViscoAcousticMaterial<N>::qp}};

template <std::size_t N>
inline const std::unordered_map<std::string, double ViscoAcousticMaterial<N>::*>
    ViscoAcousticMaterial<N>::OptionalParameterMap{
        {"Qp_exponent", &ViscoAcousticMaterial<N>::qpExponent},
        {"Q_transition_frequency", &ViscoAcousticMaterial<N>::qTransition}};

template <std::size_t Mechanisms>
struct MaterialTypeSelector<MaterialType::Viscoacoustic, Mechanisms> {
  using Type = ViscoAcousticMaterial<Mechanisms>;
};

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOACOUSTIC_DATASTRUCTURES_H_
