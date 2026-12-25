// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_EQUATIONS_VISCOACOUSTIC_MODEL_DATASTRUCTURES_H_
#define SEISSOL_SRC_EQUATIONS_VISCOACOUSTIC_MODEL_DATASTRUCTURES_H_

#include "Common/Constants.h"
#include "Equations/acoustic/Model/Datastructures.h"
#include "Equations/viscoacoustic/Model/Attenuation.h"
#include "GeneratedCode/tensor.h"
#include "Initializer/Parameters/ModelParameters.h"
#include "Initializer/PreProcessorMacros.h"
#include "Model/CommonDatastructures.h"
#include "Model/Quantities.h"
#include "Model/ScriptParameters.h"

#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <string>
#include <string_view>
#include <utility>
#include <utils/logger.h>
#include <variant>

namespace seissol::model {

// TODO: unify by solver class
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
  double qp{};
  /// lambda as the material file gave it; the fit replaces the member by the unrelaxed modulus.
  double givenLambda{};

  /// The parameters a material file gives, in the order scripts read them
  /// (model::scriptParameterNames).
  static const std::array<std::pair<std::string, double ViscoAcousticMaterial::*>, 3> ParameterList;

  ViscoAcousticMaterial() = default;
  explicit ViscoAcousticMaterial(const std::vector<double>& materialValues)
      : AcousticMaterial(materialValues) {
    for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
      this->omega[mech] = materialValues.at(2 + 2 * mech);
      this->theta[mech][0] = materialValues.at(3 + 2 * mech);
    }
    // This constructor is used to initialize a ViscoAcousticMaterial
    // from the values in Fortran. Qp and Qs are not part of the
    // material in Fortran, so we set these to NaN.
    qp = std::numeric_limits<double>::signaling_NaN();
    // nor is the modulus before the fit
    givenLambda = std::numeric_limits<double>::signaling_NaN();
  }

  explicit ViscoAcousticMaterial(const AcousticMaterial& acoustic) : AcousticMaterial(acoustic) {}

  ~ViscoAcousticMaterial() override = default;

  /**
   * Modulus defect of relaxation mechanism `mech`, i.e. the stiffness of the
   * spring in that Maxwell branch.
   *
   * fitAttenuation keeps varP/varMu/alpha/beta as locals and stores only theta,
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

  /// lambda/mu are the *unrelaxed* moduli once fitAttenuation has run.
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
   * Maxwell body: every branch stiffness positive definite, and the relaxed
   * moduli still positive.
   *
   * alpha/beta in fitAttenuation come out of a least-squares solve and are not
   * sign-constrained, so a poor Q/frequency-band combination can produce a fit
   * that reproduces the target Q but is thermodynamically inconsistent. The
   * energy output would then report a negative viscous dissipation.
   */
  [[nodiscard]] bool attenuationWellPosed() const {
    for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
      if (getDeltaBulk(mech) <= 0 || omega[mech] <= 0) {
        return false;
      }
    }
    return getBulkRelaxed() > 0;
  }

  [[nodiscard]] MaterialType getMaterialType() const override { return Type; }

  /// A quality factor that is zero or infinite is one without attenuation; with a negative one,
  /// the waves grow.
  [[nodiscard]] std::string_view violatedCondition() const override {
    const auto acoustic = AcousticMaterial::violatedCondition();
    if (!acoustic.empty()) {
      return acoustic;
    }
    if (std::isnan(qp) || qp < 0) {
      return "0 <= Qp";
    }
    return {};
  }

  void initialize(const initializer::parameters::ModelParameters& parameters) override {
    givenLambda = lambda;
    physics::fitAttenuation<Mechanisms>(*this, parameters.freqCentral, parameters.freqRatio);

    if constexpr (Mechanisms > 0) {
      if (!attenuationWellPosed()) {
        // initialize() runs per cell, and from an OpenMP loop -- warn once
        static std::atomic<bool> warned{false};
        if (!warned.exchange(true)) {
          logWarning() << "The attenuation fit produced at least one mechanism that is not"
                       << "positive definite, or non-positive relaxed moduli. The fit may still"
                       << "reproduce the target Q, but it is thermodynamically inconsistent:"
                       << "the reported viscous dissipation can become negative. Consider a"
                       << "different central frequency or frequency ratio. Further occurrences"
                       << "are not reported.";
        }
      }
    }
  }

  void scriptParameters(double* values) const override;
};

template <std::size_t N>
inline const std::array<std::pair<std::string, double ViscoAcousticMaterial<N>::*>, 3>
    ViscoAcousticMaterial<N>::ParameterList{{{"rho", &ViscoAcousticMaterial<N>::rho},
                                             {"lambda", &ViscoAcousticMaterial<N>::lambda},
                                             {"Qp", &ViscoAcousticMaterial<N>::qp}}};

/// A fluid has no shear modulus: mu is zero.
template <std::size_t N>
struct DerivedScriptParameters<ViscoAcousticMaterial<N>> {
  static constexpr std::array<std::string_view, 1> Names{"mu"};
  static void values(const ViscoAcousticMaterial<N>& /*material*/, double* values) {
    values[0] = 0.0;
  }
};

template <std::size_t N>
void ViscoAcousticMaterial<N>::scriptParameters(double* values) const {
  fillScriptParameters(*this, values);
  // the modulus the material file gave, not the unrelaxed one of the fit
  static const auto LambdaIndex = scriptParameterIndex<ViscoAcousticMaterial<N>>("lambda").value();
  values[LambdaIndex] = givenLambda;
}

} // namespace seissol::model

#endif // SEISSOL_SRC_EQUATIONS_VISCOACOUSTIC_MODEL_DATASTRUCTURES_H_
