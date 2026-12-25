// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Equations/Datastructures.h"

#include <limits>
#include <string>
#include <vector>

namespace seissol::unit_test::material_conditions {

constexpr double Infinity = std::numeric_limits<double>::infinity();
constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

/// The condition that `material` does not meet with `value` for the parameter `name` of a material
/// file; empty if it meets all.
template <typename MaterialT>
std::string violated(MaterialT material, const std::string& name, double value) {
  for (const auto& parameter : MaterialT::ParameterList) {
    if (parameter.first == name) {
      material.*parameter.second = value;
      return std::string(material.violatedCondition());
    }
  }
  return "no parameter " + name;
}

/// The conditions on rho, mu and lambda of a solid, `material` meeting all of them.
template <typename MaterialT>
void checkSolid(const MaterialT& material) {
  CHECK(material.violatedCondition().empty());

  for (const double rho : {0.0, -2700.0, Infinity, -Infinity, NaN}) {
    CAPTURE(rho);
    CHECK(violated(material, "rho", rho) == "0 < rho < inf");
  }
  for (const double mu : {-1.0, Infinity, NaN}) {
    CAPTURE(mu);
    CHECK(violated(material, "mu", mu) == "0 <= mu < inf");
  }
  for (const double lambda : {-2.0 * material.mu, Infinity, -Infinity, NaN}) {
    CAPTURE(lambda);
    CHECK(violated(material, "lambda", lambda) == "0 < lambda + 2 mu < inf");
  }

  // water
  CHECK(violated(material, "mu", 0.0).empty());
  // a negative bulk modulus
  CHECK(violated(material, "lambda", -1.9 * material.mu).empty());
}

/// The conditions on Qp or Qs, `name`.
template <typename MaterialT>
void checkQualityFactor(const MaterialT& material, const std::string& name) {
  for (const double q : {0.0, 1.0, 50.0, Infinity}) {
    CAPTURE(q);
    CHECK(violated(material, name, q).empty());
  }
  for (const double q : {-1.0, -Infinity, NaN}) {
    CAPTURE(q);
    CHECK(violated(material, name, q) == "0 <= " + name);
  }
}

/// An anisotropic material with c11 = c22 = c33 = `normal`, c12 = c13 = c23 = `coupling` and
/// c44 = c55 = c66 = `shear`.
inline model::AnisotropicMaterial cubic(double normal, double coupling, double shear) {
  model::AnisotropicMaterial material;
  material.rho = 2700.0;
  material.c11 = material.c22 = material.c33 = normal;
  material.c12 = material.c13 = material.c23 = coupling;
  material.c44 = material.c55 = material.c66 = shear;
  return material;
}

TEST_CASE("Conditions of an elastic material" * doctest::test_suite("equations")) {
  checkSolid(model::ElasticMaterial({2700.0, 3.0e10, 3.2e10}));
}

TEST_CASE("Conditions of an acoustic material" * doctest::test_suite("equations")) {
  const model::AcousticMaterial water({1000.0, 2.2e9});
  CHECK(water.violatedCondition().empty());
  for (const double value : {0.0, -1.0, Infinity, NaN}) {
    CAPTURE(value);
    CHECK(violated(water, "rho", value) == "0 < rho < inf");
    CHECK(violated(water, "lambda", value) == "0 < lambda < inf");
  }
}

TEST_CASE("Conditions of the materials with attenuation" * doctest::test_suite("equations")) {
  // an elastic file for a material with attenuation leaves the quality factors at zero
  const model::ViscoElasticMaterial<3> solid(model::ElasticMaterial({2700.0, 3.0e10, 3.2e10}));
  checkSolid(solid);
  checkQualityFactor(solid, "Qp");
  checkQualityFactor(solid, "Qs");

  const model::ViscoAcousticMaterial<3> water(model::AcousticMaterial({1000.0, 2.2e9}));
  CHECK(water.violatedCondition().empty());
  CHECK(violated(water, "rho", NaN) == "0 < rho < inf");
  CHECK(violated(water, "lambda", 0.0) == "0 < lambda < inf");
  checkQualityFactor(water, "Qp");
}

TEST_CASE("Conditions of an anisotropic material" * doctest::test_suite("equations")) {
  // transversely isotropic
  model::AnisotropicMaterial rock = cubic(97.2e9, 30.0e9, 32.4e9);
  rock.c12 = 10.0e9;
  rock.c33 = 70.0e9;
  rock.c66 = 43.6e9;
  CHECK(rock.violatedCondition().empty());

  for (const double rho : {0.0, -1.0, Infinity, NaN}) {
    CAPTURE(rho);
    CHECK(violated(rock, "rho", rho) == "0 < rho < inf");
  }
  for (const auto& parameter : model::AnisotropicMaterial::ParameterList) {
    if (parameter.first != "rho") {
      CAPTURE(parameter.first);
      CHECK(violated(rock, parameter.first, NaN) == "-inf < c11, ..., c66 < inf");
      CHECK(violated(rock, parameter.first, Infinity) == "-inf < c11, ..., c66 < inf");
    }
  }
  for (const std::string name : {"c11", "c22", "c33"}) {
    CAPTURE(name);
    CHECK(violated(rock, name, 0.0) == "0 < c11, c22, c33");
  }

  // a wave of some direction has no real speed: with a negative shear modulus, a coupling larger
  // than the normal moduli, of either sign, and a coupling of normal and shear too large
  const std::string noSpeed = "real wave speeds in all directions";
  for (const std::string name : {"c44", "c55", "c66"}) {
    CAPTURE(name);
    CHECK(violated(rock, name, -1.0e9) == noSpeed);
  }
  CHECK(cubic(3.0, 4.0, 1.0).violatedCondition() == noSpeed);
  CHECK(cubic(3.0, -6.0, 1.0).violatedCondition() == noSpeed);
  CHECK(violated(rock, "c15", 90.0e9) == noSpeed);

  // water, whose stiffness is singular
  CHECK(cubic(2.2e9, 2.2e9, 0.0).violatedCondition().empty());
  // the stiffness has a negative eigenvalue -- the bulk modulus -- but all speeds are real
  CHECK(cubic(0.5, -1.5, 1.0).violatedCondition().empty());
}

TEST_CASE("Conditions of a poroelastic material" * doctest::test_suite("equations")) {
  // bulk_solid, rho, lambda, mu, porosity, permeability, tortuosity, bulk_fluid, rho_fluid and
  // viscosity
  const model::PoroElasticMaterial sandstone(std::vector<double>{
      2.0e10, 2080.0, 5.28e9, 6.40e9, 0.4, 6.0e-13, 2.0, 2.5e9, 1040.0, 1.0e-3});
  CHECK(sandstone.violatedCondition().empty());

  CHECK(violated(sandstone, "rho", NaN) == "0 < rho < inf");
  CHECK(violated(sandstone, "mu", -1.0) == "0 <= mu < inf");
  CHECK(violated(sandstone, "lambda", -1.28e10) == "0 < lambda + 2 mu < inf");

  for (const std::string name : {"bulk_solid", "tortuosity", "bulk_fluid", "rho_fluid"}) {
    for (const double value : {0.0, -1.0, Infinity, NaN}) {
      CAPTURE(name);
      CAPTURE(value);
      CHECK(violated(sandstone, name, value) == "0 < " + name + " < inf");
    }
  }
  for (const double porosity : {0.0, -0.1, 1.1, NaN}) {
    CAPTURE(porosity);
    CHECK(violated(sandstone, "porosity", porosity) == "0 < porosity <= 1");
  }
  for (const double permeability : {0.0, -1.0, NaN}) {
    CAPTURE(permeability);
    CHECK(violated(sandstone, "permeability", permeability) == "0 < permeability");
  }
  for (const double viscosity : {-1.0, Infinity, NaN}) {
    CAPTURE(viscosity);
    CHECK(violated(sandstone, "viscosity", viscosity) == "0 <= viscosity < inf");
  }

  // a fluid without friction
  CHECK(violated(sandstone, "viscosity", 0.0).empty());
  CHECK(violated(sandstone, "permeability", Infinity).empty());

  auto withConductance = sandstone;
  for (const double conductance : {0.0, 1.0e-9, Infinity}) {
    CAPTURE(conductance);
    withConductance.interfaceConductance = conductance;
    CHECK(withConductance.violatedCondition().empty());
  }
  for (const double conductance : {-1.0, NaN}) {
    CAPTURE(conductance);
    withConductance.interfaceConductance = conductance;
    CHECK(withConductance.violatedCondition() == "0 <= interface_conductance");
  }

  // the frame stiffer than its grains and the fluid together, as with bulk_solid in GPa; and a
  // fluid with less inertia than its mass
  CHECK(violated(sandstone, "bulk_solid", 20.0) ==
        "lambda + 2/3 mu < bulk_solid (1 - porosity + porosity bulk_solid / bulk_fluid)");
  CHECK(violated(sandstone, "tortuosity", 0.1) ==
        "0 < (1 - porosity) rho + porosity rho_fluid (1 - 1 / tortuosity)");
}

} // namespace seissol::unit_test::material_conditions
