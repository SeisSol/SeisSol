// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_RATEANDSTATEINITIALIZER_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_RATEANDSTATEINITIALIZER_H_

#include "BaseDRInitializer.h"

namespace seissol::dr::initializer {

/**
 * Derived initializer class for the common part of RateAndState friction laws
 * For the slip and aging law, this initializer is sufficient
 */
class RateAndStateInitializer : public BaseDRInitializer {
  public:
  using BaseDRInitializer::BaseDRInitializer;

  /**
   * Computes the initial friction and state from the stress at the start and the initial slip rate;
   * takes f0, muW and b from the parameter file if the fault files do not provide them
   */
  void deriveInitialState(DynamicRupture::Storage& drStorage) override;

  protected:
  /**
   * Reads the faults, and tells where the parameters f0, muW and b come from
   */
  void readFault(DynamicRupture::Storage& drStorage) override;

  /**
   * Adds the additional parameters rs_sl0, rs_a and, if available, rs_f0, rs_muw and rs_b
   */
  void addAdditionalParameters(std::unordered_map<std::string, void*>& parameterToStorageMap,
                               DynamicRupture::Layer& layer) override;

  /// The state variable, in the unit of the friction law, and the friction coefficient that a point
  /// starts with.
  struct StateAndFriction {
    double stateVariable;
    double frictionCoefficient;
  };

  /**
   * Computes the initial stateVariable and frictionCoefficient
   * \f[ \mathbf{\tau} = \sqrt{\tau_{XY}^2 + \tau_{XZ}^2} \f]
   * \f[ \psi = \frac{sl_0}{sr_0} \cdot \exp\left(\frac{a \cdot \log\left(2
   * \sinh\left[\left|\frac{\mathbf{\tau}}{a \cdot p}\right|\right]\right) - f_0 - a \cdot
   * \log\left(\frac{sr_{ini}}{sr_0}\right)}{b}\right) \f] \f[ \mu = a \cdot \sinh^{-1}\left(
   * \frac{sr_{ini}}{2 \cdot sr_0} \cdot \exp\left(\frac{f_0 + b \cdot \log\left(\frac{sr_0 \cdot
   * \psi}{sl_0}\right)}{a}\right) \right) \f]
   * @param traction1 \f$ \tau_{XY} \f$
   * @param traction2 \f$ \tau_{XZ} \f$
   * @param pressure \f$ p \f$, the effective normal stress
   * @param rsA \f$ a \f$
   * @param rsB \f$ b \f$
   * @param rsSl0 \f$ sl_0 \f$
   * @param rsSr0 \f$ sr_0 \f$
   * @param rsF0 \f$ f_0 \f$
   * @param initialSlipRate \f$ sr_{ini} \f$
   * @return \f$ \left( \psi, \mu \right) \f$
   */
  virtual StateAndFriction computeInitialStateAndFriction(double traction1,
                                                          double traction2,
                                                          double pressure,
                                                          double rsA,
                                                          double rsB,
                                                          double rsSl0,
                                                          double rsSr0,
                                                          double rsF0,
                                                          double initialSlipRate);
};

/**
 * Derived initializer class for FastVelocityWeakening friction laws
 */
class RateAndStateFastVelocityInitializer : public RateAndStateInitializer {
  public:
  using RateAndStateInitializer::RateAndStateInitializer;

  protected:
  /**
   * Adds the additional parameters rs_srW
   */
  void addAdditionalParameters(std::unordered_map<std::string, void*>& parameterToStorageMap,
                               DynamicRupture::Layer& layer) override;

  /**
  \f[ \mathbf{\tau} = \sqrt{\tau_{XY}^2 + \tau_{XZ}^2}; \f]
  \f[ \psi = a \cdot \log\left(\frac{2 \cdot sr_0}{sr_{ini}} \cdot
  \sinh\left(\left|\frac{\mathbf{\tau}}{(a \cdot p)}\right|\right)\right); \f] \f[ \mu = a \cdot
  \sinh^{-1}\left(\frac{sr_{ini}}{2 \cdot sr_0} \cdot \exp\left(\frac{\psi}{a}\right)\right); \f]
   * Computes the initial stateVariable and frictionCoefficient
   * @param traction1 \f$ \tau_{XY} \f$
   * @param traction2 \f$ \tau_{XZ} \f$
   * @param pressure \f$ p \f$, the effective normal stress
   * @param rsA \f$ a \f$
   * @param rsB not needed by this law
   * @param rsSl0 not needed by this law
   * @param rsSr0 \f$ sr_0 \f$
   * @param rsF0 not needed by this law
   * @param initialSlipRate \f$ sr_{ini} \f$
   * @return \f$ \left( \psi, \mu \right) \f$
   */
  StateAndFriction computeInitialStateAndFriction(double traction1,
                                                  double traction2,
                                                  double pressure,
                                                  double rsA,
                                                  double rsB,
                                                  double rsSl0,
                                                  double rsSr0,
                                                  double rsF0,
                                                  double initialSlipRate) override;
};

/**
 * Derived initializer class for the severe velocity weakening friction law
 */
class RateAndStateSevereVelocityInitializer : public RateAndStateInitializer {
  public:
  using RateAndStateInitializer::RateAndStateInitializer;

  protected:
  /**
   * Computes the initial stateVariable and frictionCoefficient of the law
   * \f[ \mu = f_0 + a \frac{V}{V + sr_0} - b \frac{\psi}{\psi + sl_0}, \f]
   * such that the fault slips at the initial slip rate under the initial traction:
   * \f[ \mathbf{\tau} = \sqrt{\tau_{XY}^2 + \tau_{XZ}^2}, \quad
   * q = \frac{1}{b} \left( f_0 + a \frac{sr_{ini}}{sr_{ini} + sr_0} -
   * \left|\frac{\mathbf{\tau}}{p}\right| \right), \quad
   * \psi = sl_0 \frac{q}{1 - q}, \quad \mu = \left|\frac{\mathbf{\tau}}{p}\right|. \f]
   * A traction above the friction of the healed fault, q < 0, needs a negative state. A traction
   * at or below the friction of the fully weakened fault, q >= 1, cannot slip at the initial slip
   * rate in any state: the fault is locked there, and it starts healed, in the steady state of the
   * initial slip rate,
   * \f[ \psi = sl_0 \frac{sr_{ini}}{sr_0}, \quad
   * \mu = f_0 + (a - b) \frac{sr_{ini}}{sr_{ini} + sr_0}. \f]
   * @param traction1 \f$ \tau_{XY} \f$
   * @param traction2 \f$ \tau_{XZ} \f$
   * @param pressure \f$ p \f$, the effective normal stress
   * @param rsA \f$ a \f$
   * @param rsB \f$ b \f$
   * @param rsSl0 \f$ sl_0 \f$
   * @param rsSr0 \f$ sr_0 \f$
   * @param rsF0 \f$ f_0 \f$
   * @param initialSlipRate \f$ sr_{ini} \f$
   * @return \f$ \left( \psi, \mu \right) \f$
   */
  StateAndFriction computeInitialStateAndFriction(double traction1,
                                                  double traction2,
                                                  double pressure,
                                                  double rsA,
                                                  double rsB,
                                                  double rsSl0,
                                                  double rsSr0,
                                                  double rsF0,
                                                  double initialSlipRate) override;
};

/// What the initializers of all rate-and-state friction laws with thermal pressurization have in
/// common, which is the temperature and the pore pressure of the shear zone. They derive from it
/// besides the initializer of their law, and call both.
class ThermalPressurizationInitializer {
  public:
  explicit ThermalPressurizationInitializer(
      const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters,
      const std::set<std::string>& faultParameterNames);
  /**
   * Sets temperature and pressure to their initial values, and their coefficients on the wavenumber
   * grid to 0
   */
  void deriveInitialState(DynamicRupture::Storage& drStorage);

  /**
   * As BaseDRInitializer::faultNameAlternatives() (TODO: make common base class)
   */
  std::string faultNameAlternatives(const std::vector<std::string>& parameter);

  protected:
  /**
   * Adds the additional parameters tp_halfWidthShearZone and tp_hydraulicDiffusivity
   */
  void addAdditionalParameters(std::unordered_map<std::string, void*>& parameterToStorageMap,
                               DynamicRupture::Layer& layer);

  private:
  std::shared_ptr<seissol::initializer::parameters::DRParameters> drParameters_;
  std::set<std::string> faultParameterNames_;
};

/**
 * Derived initializer class for the aging and the slip law with additional thermal pressurization
 */
class RateAndStateThermalPressurizationInitializer : public RateAndStateInitializer,
                                                     public ThermalPressurizationInitializer {
  public:
  RateAndStateThermalPressurizationInitializer(
      const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters,
      const FaultMesh& faultMesh,
      data::ModelLoader models);

  /// without a mesh and fault files (see BaseDRInitializer)
  explicit RateAndStateThermalPressurizationInitializer(
      const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters);

  /**
   * Derives the initial state of the friction law, then that of the thermal pressurization
   */
  void deriveInitialState(DynamicRupture::Storage& drStorage) override;

  protected:
  /**
   * Adds the additional parameters of the friction law and of the thermal pressurization
   */
  void addAdditionalParameters(std::unordered_map<std::string, void*>& parameterToStorageMap,
                               DynamicRupture::Layer& layer) override;
};

/**
 * Derived initializer class for FastVelocityWeakening friction law with additional thermal
 * pressurization
 */
class RateAndStateFastVelocityThermalPressurizationInitializer
    : public RateAndStateFastVelocityInitializer,
      public ThermalPressurizationInitializer {
  public:
  RateAndStateFastVelocityThermalPressurizationInitializer(
      const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters,
      const FaultMesh& faultMesh,
      data::ModelLoader models);

  /// without a mesh and fault files (see BaseDRInitializer)
  explicit RateAndStateFastVelocityThermalPressurizationInitializer(
      const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters);

  /**
   * Derives the initial state of the friction law, then that of the thermal pressurization
   */
  void deriveInitialState(DynamicRupture::Storage& drStorage) override;

  protected:
  /**
   * Adds the additional parameters of the friction law and of the thermal pressurization
   */
  void addAdditionalParameters(std::unordered_map<std::string, void*>& parameterToStorageMap,
                               DynamicRupture::Layer& layer) override;
};

/**
 * Derived initializer class for the severe velocity weakening friction law with additional thermal
 * pressurization
 */
class RateAndStateSevereVelocityThermalPressurizationInitializer
    : public RateAndStateSevereVelocityInitializer,
      public ThermalPressurizationInitializer {
  public:
  RateAndStateSevereVelocityThermalPressurizationInitializer(
      const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters,
      const FaultMesh& faultMesh,
      data::ModelLoader models);

  /// without a mesh and fault files (see BaseDRInitializer)
  explicit RateAndStateSevereVelocityThermalPressurizationInitializer(
      const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters);

  /**
   * Derives the initial state of the friction law, then that of the thermal pressurization
   */
  void deriveInitialState(DynamicRupture::Storage& drStorage) override;

  protected:
  /**
   * Adds the additional parameters of the friction law and of the thermal pressurization
   */
  void addAdditionalParameters(std::unordered_map<std::string, void*>& parameterToStorageMap,
                               DynamicRupture::Layer& layer) override;
};

} // namespace seissol::dr::initializer

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_RATEANDSTATEINITIALIZER_H_
