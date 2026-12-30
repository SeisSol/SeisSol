// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Data/ParameterReader.h"
#include "Core/Geometry/FaultOrientation.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Output/FaultOutputParameters.h"
#include "Features/DynamicRupture/Setup/ReadParameters.h"

#include <cmath>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include <yaml-cpp/yaml.h>

namespace seissol::unit_test {
using namespace seissol::initializer::parameters;
using namespace seissol::dr::misc;

// ---------------------------------------------------------------------------
// FrictionLawType: all enum values have unique integer representations
// ---------------------------------------------------------------------------

TEST_CASE("FrictionLawType enum values are unique" * doctest::test_suite("initializer")) {
  std::set<unsigned int> values;
  const auto insert = [&](FrictionLawType t) {
    auto [it, inserted] = values.insert(static_cast<unsigned int>(t));
    CHECK_MESSAGE(inserted, "Duplicate FrictionLawType value: ", static_cast<unsigned int>(t));
  };

  insert(FrictionLawType::NoFault);
  insert(FrictionLawType::LinearSlipWeakeningLegacy);
  insert(FrictionLawType::LinearSlipWeakening);
  insert(FrictionLawType::LinearSlipWeakeningBimaterial);
  insert(FrictionLawType::LinearSlipWeakeningTPApprox);
  insert(FrictionLawType::RateAndStateAgingLaw);
  insert(FrictionLawType::RateAndStateSlipLaw);
  insert(FrictionLawType::RateAndStateFastVelocityWeakening);
  insert(FrictionLawType::ImposedSlipRatesYoffe);
  insert(FrictionLawType::ImposedSlipRatesGaussian);
  insert(FrictionLawType::ImposedSlipRatesDelta);
  insert(FrictionLawType::RateAndStateSevereVelocityWeakening);
  insert(FrictionLawType::RateAndStateAgingNucleation);

  // 13 distinct values
  CHECK(values.size() == 13);
}

// ---------------------------------------------------------------------------
// OutputType enum values
// ---------------------------------------------------------------------------

TEST_CASE("OutputType enum values" * doctest::test_suite("initializer")) {
  CHECK(static_cast<int>(OutputType::None) == 0);
  CHECK(static_cast<int>(OutputType::AtPickpoint) == 3);
  CHECK(static_cast<int>(OutputType::Elementwise) == 4);
  CHECK(static_cast<int>(OutputType::AtPickpointAndElementwise) == 5);
}

// ---------------------------------------------------------------------------
// SlipRateOutputType enum values
// ---------------------------------------------------------------------------

TEST_CASE("SlipRateOutputType enum values" * doctest::test_suite("initializer")) {
  CHECK(static_cast<int>(SlipRateOutputType::VelocityDifference) == 0);
  CHECK(static_cast<int>(SlipRateOutputType::TractionsAndFailure) == 1);
}

// ---------------------------------------------------------------------------
// readDRParameters: defaults with empty section
// ---------------------------------------------------------------------------

TEST_CASE("readDRParameters defaults" * doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    dynamicrupture: {}
  )");
  ParameterReader reader(node, "", false);
  auto params = readDRParameters(
      &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

  CHECK(params.frictionLawType == FrictionLawType::NoFault);
  CHECK(params.refPointMethod == RefPointMethod::Point);
  CHECK(params.slipRateOutputType == SlipRateOutputType::TractionsAndFailure);
  CHECK(params.isThermalPressureOn == false);
  CHECK(params.isNonlinearDampingOn == false);
  CHECK(params.referencePoint[0] == doctest::Approx(0.0));
  CHECK(params.referencePoint[1] == doctest::Approx(0.0));
  CHECK(params.referencePoint[2] == doctest::Approx(0.0));
  CHECK(params.healingThreshold == doctest::Approx(-1.0));
  CHECK(params.nucleationCount == 1);
  CHECK(params.stateResampling == StateResampling::Full);
  CHECK(params.frictionTimeRule == FrictionTimeRule::Box);
}

// ---------------------------------------------------------------------------
// readDRParameters: specific friction law
// ---------------------------------------------------------------------------

TEST_CASE("readDRParameters with linear slip weakening" * doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    dynamicrupture:
      fl: 16
      xref: 1.0
      yref: 2.0
      zref: 3.0
  )");
  ParameterReader reader(node, "", false);
  auto params = readDRParameters(
      &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

  CHECK(params.frictionLawType == FrictionLawType::LinearSlipWeakening);
  CHECK(params.referencePoint[0] == doctest::Approx(1.0));
  CHECK(params.referencePoint[1] == doctest::Approx(2.0));
  CHECK(params.referencePoint[2] == doctest::Approx(3.0));
}

// ---------------------------------------------------------------------------
// readDRParameters: resampling of the state variable
// ---------------------------------------------------------------------------

TEST_CASE("readDRParameters with a choice of the state resampling" *
          doctest::test_suite("initializer")) {
  const auto resampling = [](const std::string& entry) {
    const YAML::Node node = YAML::Load("dynamicrupture:\n  fl: 16\n" + entry);
    ParameterReader reader(node, "", false);
    return readDRParameters(
               &reader,
               RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1})
        .stateResampling;
  };

  CHECK(resampling("") == StateResampling::Full);
  CHECK(resampling("  stateresampling: full\n") == StateResampling::Full);
  CHECK(resampling("  stateresampling: none\n") == StateResampling::None);
  CHECK(resampling("  stateresampling: None\n") == StateResampling::None);
}

// ---------------------------------------------------------------------------
// readDRParameters: how the slip rate is integrated over a time step
// ---------------------------------------------------------------------------

TEST_CASE("readDRParameters with a choice of the friction time rule" *
          doctest::test_suite("initializer")) {
  const auto read = [](const std::string& entries) {
    const YAML::Node node = YAML::Load("dynamicrupture:\n" + entries);
    ParameterReader reader(node, "", false);
    return readDRParameters(
        &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});
  };

  CHECK(read("  fl: 16\n").frictionTimeRule == FrictionTimeRule::Box);
  CHECK(read("  fl: 16\n  frictiontimerule: box\n").frictionTimeRule == FrictionTimeRule::Box);

  // linear slip weakening, under either number, and with the approximated thermal pressurization
  for (const std::string law : {"2", "16", "1058"}) {
    CAPTURE(law);
    const auto params = read("  fl: " + law + "\n  frictiontimerule: Collocation\n");
    CHECK(params.frictionTimeRule == FrictionTimeRule::Collocation);
    CHECK(params.frictionTimeSweeps == 2);
  }
  CHECK(read("  fl: 16\n  frictiontimerule: collocation\n  frictiontimesweeps: 4\n")
            .frictionTimeSweeps == 4);

  // without a fault, there is nothing to refuse
  CHECK(read("  fl: 0\n  frictiontimerule: collocation\n").frictionTimeRule ==
        FrictionTimeRule::Collocation);
}

// ---------------------------------------------------------------------------
// readDRParameters: imposed slip rate → forces SlipRateOutputType correction
// ---------------------------------------------------------------------------

TEST_CASE("readDRParameters imposed slip rates forces output type" *
          doctest::test_suite("initializer")) {
  // ImposedSlipRatesYoffe = 33; default slipRateOutputType = TractionsAndFailure(1)
  // The code should auto-correct this to VelocityDifference(0)
  const YAML::Node node = YAML::Load(R"(
    dynamicrupture:
      fl: 33
  )");
  ParameterReader reader(node, "", false);
  auto params = readDRParameters(
      &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

  CHECK(params.frictionLawType == FrictionLawType::ImposedSlipRatesYoffe);
  CHECK(params.slipRateOutputType == SlipRateOutputType::VelocityDifference);
}

TEST_CASE("readDRParameters Gaussian imposed also corrects" * doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    dynamicrupture:
      fl: 34
  )");
  ParameterReader reader(node, "", false);
  auto params = readDRParameters(
      &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

  CHECK(params.frictionLawType == FrictionLawType::ImposedSlipRatesGaussian);
  CHECK(params.slipRateOutputType == SlipRateOutputType::VelocityDifference);
}

// ---------------------------------------------------------------------------
// readDRParameters: the fault files
// ---------------------------------------------------------------------------

TEST_CASE("readDRParameters takes the fault files of single simulations" *
          doctest::test_suite("initializer")) {
  const auto read = [](const char* text) {
    const YAML::Node node = YAML::Load(text);
    ParameterReader reader(node, "", false);
    return readDRParameters(
        &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 2});
  };

  SUBCASE("one for all") {
    const auto params = read(R"(
      dynamicrupture:
        modelfilename: all.yaml
    )");
    CHECK(params.isDynamicRuptureEnabled);
    REQUIRE(params.faultFileNames.size() == 2);
    CHECK(params.faultFileNames[0] == "all.yaml");
    CHECK_FALSE(params.faultFileNames[1].has_value());
  }
  SUBCASE("one for each") {
    const auto params = read(R"(
      dynamicrupture:
        modelfilename0: first.yaml
        modelfilename1: second.yaml
    )");
    CHECK(params.isDynamicRuptureEnabled);
    CHECK(params.faultFileNames[0] == "first.yaml");
    CHECK(params.faultFileNames[1] == "second.yaml");
  }
  SUBCASE("an empty name is no file") {
    const auto params = read(R"(
      dynamicrupture:
        modelfilename: ''
        modelfilename1: ''
    )");
    CHECK_FALSE(params.isDynamicRuptureEnabled);
    CHECK_FALSE(params.faultFileNames[0].has_value());
    CHECK_FALSE(params.faultFileNames[1].has_value());
  }
}

// ---------------------------------------------------------------------------
// readDRParameters: rate and state requires extra parameters
// ---------------------------------------------------------------------------

TEST_CASE("readDRParameters rate and state" * doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    dynamicrupture:
      fl: 3
      rs_f0: 0.6
      rs_b: 0.012
      rs_sr0: 1.0e-6
      rs_inisliprate1: 1.0e-16
      rs_inisliprate2: 0.0
  )");
  ParameterReader reader(node, "", false);
  auto params = readDRParameters(
      &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

  CHECK(params.frictionLawType == FrictionLawType::RateAndStateAgingLaw);
  CHECK(params.rsF0 == doctest::Approx(0.6));
  CHECK(params.rsB == doctest::Approx(0.012));
  CHECK(params.rsSr0 == doctest::Approx(1.0e-6));
}

// ---------------------------------------------------------------------------
// readDRParameters: thermal pressurization
// ---------------------------------------------------------------------------

TEST_CASE("readDRParameters takes thermal pressurization with rate and state and slip weakening" *
          doctest::test_suite("initializer")) {
  for (const int law : {3, 4, 7, 103, 16, 2, 6}) {
    CAPTURE(law);
    YAML::Node node = YAML::Load(R"(
      dynamicrupture:
        modelfilename: fault.yaml
        rs_f0: 0.6
        rs_b: 0.012
        rs_sr0: 1.0e-6
        rs_muw: 0.2
        rs_inisliprate1: 1.0e-16
        rs_inisliprate2: 0.0
        pc_vstar: 1.0
        pc_prakashlength: 0.2
        thermalpress: 1
        tp_initemp: 483.15
        tp_inipressure: -80.0e6
        tp_thermaldiffusivity: 1.0e-6
        tp_heatcapacity: 2.7e6
        tp_undrainedtpresponse: 0.1e6
    )");
    node["dynamicrupture"]["fl"] = law;
    ParameterReader reader(node, "", false);
    const auto params = readDRParameters(
        &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

    CHECK(params.isDynamicRuptureEnabled);
    CHECK(params.isThermalPressureOn);
    CHECK(params.initialPressure == doctest::Approx(-80.0e6));
    CHECK(params.thermalDiffusivity == doctest::Approx(1.0e-6));
  }
}

TEST_CASE("readDRParameters needs no thermal pressurization without a fault" *
          doctest::test_suite("initializer")) {
  // The law with the approximate pressurization does not take the full one, which is an error if
  // there is a fault. Without a fault file there is none, and the parameters of the pressurization
  // are not asked for either.
  const YAML::Node node = YAML::Load(R"(
    dynamicrupture:
      fl: 1058
      thermalpress: 1
  )");
  ParameterReader reader(node, "", false);
  const auto params = readDRParameters(
      &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

  CHECK_FALSE(params.isDynamicRuptureEnabled);
  CHECK_FALSE(params.isThermalPressureOn);
}

// ---------------------------------------------------------------------------
// readDRParameters: nonlinear radiation damping
// ---------------------------------------------------------------------------

TEST_CASE("readDRParameters takes nonlinear radiation damping with slip weakening" *
          doctest::test_suite("initializer")) {
  for (const int law : {16, 2, 6, 1058}) {
    CAPTURE(law);
    YAML::Node node = YAML::Load(R"(
      dynamicrupture:
        modelfilename: fault.yaml
        pc_vstar: 1.0
        pc_prakashlength: 0.2
        nonlinearradiationdamping: 1
        nrd_exponent: 16
    )");
    node["dynamicrupture"]["fl"] = law;
    ParameterReader reader(node, "", false);
    const auto params = readDRParameters(
        &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

    CHECK(params.isDynamicRuptureEnabled);
    CHECK(params.isNonlinearDampingOn);
    CHECK(params.dampingExponent == doctest::Approx(16.0));
  }
}

TEST_CASE("readDRParameters needs no nonlinear radiation damping without a fault" *
          doctest::test_suite("initializer")) {
  // A rate-and-state law takes no such damping, which is an error if there is a fault. Without a
  // fault file there is none, and the exponent is not asked for either.
  const YAML::Node node = YAML::Load(R"(
    dynamicrupture:
      fl: 0
      nonlinearradiationdamping: 1
  )");
  ParameterReader reader(node, "", false);
  const auto params = readDRParameters(
      &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

  CHECK_FALSE(params.isDynamicRuptureEnabled);
  CHECK_FALSE(params.isNonlinearDampingOn);
}

// ---------------------------------------------------------------------------
// readDRParameters: the regularization after Prakash and Clifton
// ---------------------------------------------------------------------------

TEST_CASE("readDRParameters takes the regularization with every law that has a strength" *
          doctest::test_suite("initializer")) {
  for (const int law : {16, 2, 6, 1058, 3, 4, 7, 103}) {
    for (const int thermalPress : {0, 1}) {
      for (const bool given : {false, true}) {
        CAPTURE(law);
        CAPTURE(thermalPress);
        CAPTURE(given);
        if (law == 1058 && thermalPress == 1) {
          continue;
        }
        YAML::Node node = YAML::Load(R"(
          dynamicrupture:
            modelfilename: fault.yaml
            pc_vstar: 1.0
            pc_prakashlength: 0.2
            rs_f0: 0.6
            rs_b: 0.012
            rs_sr0: 1.0e-6
            rs_inisliprate1: 1.0e-12
            rs_inisliprate2: 0.0
            rs_muw: 0.2
            tp_initemp: 483.15
            tp_inipressure: -80.0e6
            tp_thermaldiffusivity: 1.0e-6
            tp_heatcapacity: 2.7e6
            tp_undrainedtpresponse: 0.1e6
        )");
        node["dynamicrupture"]["fl"] = law;
        node["dynamicrupture"]["thermalpress"] = thermalPress;
        if (given) {
          node["dynamicrupture"]["prakashclifton"] = 1;
        }
        ParameterReader reader(node, "", false);
        const auto params = readDRParameters(
            &reader,
            RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

        CHECK(params.isDynamicRuptureEnabled);
        // FL=6 is linear slip weakening with it
        CHECK(params.isPrakashCliftonOn == (given || law == 6));
        CHECK(static_cast<int>(params.frictionLawType) == (law == 2 || law == 6 ? 16 : law));
        if (params.isPrakashCliftonOn) {
          CHECK(params.vStar == 1.0);
          CHECK(params.prakashLength == 0.2);
        }
      }
    }
  }
}

TEST_CASE("readDRParameters needs no regularization without a fault" *
          doctest::test_suite("initializer")) {
  // a law without a strength, which is an error with the regularization if there is a fault
  const YAML::Node node = YAML::Load(R"(
    dynamicrupture:
      fl: 0
      prakashclifton: 1
  )");
  ParameterReader reader(node, "", false);
  const auto params = readDRParameters(
      &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

  CHECK_FALSE(params.isDynamicRuptureEnabled);
  CHECK_FALSE(params.isPrakashCliftonOn);
}

// ---------------------------------------------------------------------------
// readDRParameters: the temperature that weakens the contacts on the fault
// ---------------------------------------------------------------------------

TEST_CASE("readDRParameters takes a weakening temperature with thermal pressurization" *
          doctest::test_suite("initializer")) {
  for (const bool given : {false, true}) {
    CAPTURE(given);
    YAML::Node node = YAML::Load(R"(
      dynamicrupture:
        fl: 103
        modelfilename: fault.yaml
        rs_f0: 0.6
        rs_b: 0.012
        rs_sr0: 1.0e-6
        rs_muw: 0.2
        rs_inisliprate1: 1.0e-16
        rs_inisliprate2: 0.0
        thermalpress: 1
        tp_initemp: 483.15
        tp_inipressure: -80.0e6
        tp_thermaldiffusivity: 1.0e-6
        tp_heatcapacity: 2.7e6
        tp_undrainedtpresponse: 0.1e6
    )");
    if (given) {
      node["dynamicrupture"]["rs_weakeningtemp"] = 1173.15;
    }
    ParameterReader reader(node, "", false);
    const auto params = readDRParameters(
        &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

    CHECK(params.isDynamicRuptureEnabled);
    const dr::FrictionLawParameters<double> lawParameters(params);
    if (given) {
      CHECK(params.weakeningTemperature == 1173.15);
      CHECK(lawParameters.inverseFlashRange == doctest::Approx(1.0 / 690.0));
    } else {
      CHECK(std::isinf(params.weakeningTemperature));
      CHECK(lawParameters.inverseFlashRange == 0);
    }
  }
}

TEST_CASE("readDRParameters needs no weakening temperature without a fault" *
          doctest::test_suite("initializer")) {
  // a law that does not take the temperature, which is an error if there is a fault
  const YAML::Node node = YAML::Load(R"(
    dynamicrupture:
      fl: 16
      rs_weakeningtemp: 1173.15
  )");
  ParameterReader reader(node, "", false);
  const auto params = readDRParameters(
      &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

  CHECK_FALSE(params.isDynamicRuptureEnabled);
  CHECK(std::isinf(params.weakeningTemperature));
}

TEST_CASE("readDRParameters takes the exponent of the fast velocity weakening" *
          doctest::test_suite("initializer")) {
  for (const double exponent : {0.0, 0.5, 1.0}) {
    CAPTURE(exponent);
    YAML::Node node = YAML::Load(R"(
      dynamicrupture:
        fl: 103
        modelfilename: fault.yaml
        rs_f0: 0.6
        rs_b: 0.012
        rs_sr0: 1.0e-6
        rs_muw: 0.2
        rs_inisliprate1: 1.0e-16
        rs_inisliprate2: 0.0
    )");
    // (zero: none is given)
    if (exponent > 0) {
      node["dynamicrupture"]["rs_weakeningexponent"] = exponent;
    }
    ParameterReader reader(node, "", false);
    const auto params = readDRParameters(
        &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

    CHECK(params.weakeningExponent == (exponent > 0 ? exponent : 1.0));
    CHECK(dr::FrictionLawParameters<double>(params).weakeningExponent == params.weakeningExponent);
  }
}

TEST_CASE("readDRParameters needs no exponent of the weakening without a fault" *
          doctest::test_suite("initializer")) {
  // a law that does not take the exponent, which is an error if there is a fault
  const YAML::Node node = YAML::Load(R"(
    dynamicrupture:
      fl: 16
      rs_weakeningexponent: 0.5
  )");
  ParameterReader reader(node, "", false);
  const auto params = readDRParameters(
      &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

  CHECK_FALSE(params.isDynamicRuptureEnabled);
  CHECK(params.weakeningExponent == 1.0);
}

// ---------------------------------------------------------------------------
// readDRParameters: the dilatancy of the shear zone
// ---------------------------------------------------------------------------

TEST_CASE("readDRParameters takes the dilatancy with the laws of rate and state" *
          doctest::test_suite("initializer")) {
  for (const int law : {3, 4, 7, 103, 16}) {
    for (const bool given : {false, true}) {
      CAPTURE(law);
      CAPTURE(given);
      if (law == 16 && given) {
        // an error
        continue;
      }
      YAML::Node node = YAML::Load(R"(
        dynamicrupture:
          modelfilename: fault.yaml
          rs_f0: 0.6
          rs_b: 0.012
          rs_sr0: 1.0e-6
          rs_inisliprate1: 1.0e-12
          rs_inisliprate2: 0.0
          rs_muw: 0.2
      )");
      node["dynamicrupture"]["fl"] = law;
      if (given) {
        node["dynamicrupture"]["dilatancy"] = 1;
        node["dynamicrupture"]["dil_storage"] = 5.0e-11;
        node["dynamicrupture"]["dil_referencesliprate"] = 1.0e-9;
      }
      ParameterReader reader(node, "", false);
      const auto params = readDRParameters(
          &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

      CHECK(params.isDynamicRuptureEnabled);
      CHECK(params.isDilatancyOn == given);
      if (given) {
        CHECK(params.dilatancyStorage == 5.0e-11);
        CHECK(params.dilatancyReferenceSlipRate == 1.0e-9);
      }
    }
  }
}

TEST_CASE("readDRParameters needs no dilatancy without a fault" *
          doctest::test_suite("initializer")) {
  // a law that does not take the dilatancy, which is an error if there is a fault
  const YAML::Node node = YAML::Load(R"(
    dynamicrupture:
      fl: 16
      dilatancy: 1
  )");
  ParameterReader reader(node, "", false);
  const auto params = readDRParameters(
      &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

  CHECK_FALSE(params.isDynamicRuptureEnabled);
  CHECK_FALSE(params.isDilatancyOn);
}

// ---------------------------------------------------------------------------
// readDRParameters: the viscous flow of the shear zone
// ---------------------------------------------------------------------------

TEST_CASE("readDRParameters takes the flow of the shear zone with every law of rate and state" *
          doctest::test_suite("initializer")) {
  for (const int law : {3, 4, 7, 103}) {
    for (const bool given : {false, true}) {
      CAPTURE(law);
      CAPTURE(given);
      YAML::Node node = YAML::Load(R"(
        dynamicrupture:
          modelfilename: fault.yaml
          rs_f0: 0.6
          rs_b: 0.012
          rs_sr0: 1.0e-6
          rs_inisliprate1: 1.0e-12
          rs_inisliprate2: 0.0
          rs_muw: 0.2
      )");
      node["dynamicrupture"]["fl"] = law;
      if (given) {
        node["dynamicrupture"]["viscousflow"] = 1;
        node["dynamicrupture"]["flow_referencesliprate"] = 1.0e-3;
      }
      ParameterReader reader(node, "", false);
      const auto params = readDRParameters(
          &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

      CHECK(params.isDynamicRuptureEnabled);
      CHECK(params.isViscousFlowOn == given);
      CHECK(params.flowReferenceSlipRate == (given ? 1.0e-3 : 1.0));
    }
  }
}

TEST_CASE("readDRParameters needs no flow of the shear zone without a fault" *
          doctest::test_suite("initializer")) {
  // a law that does not take the flow, which is an error if there is a fault
  const YAML::Node node = YAML::Load(R"(
    dynamicrupture:
      fl: 16
      viscousflow: 1
  )");
  ParameterReader reader(node, "", false);
  const auto params = readDRParameters(
      &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

  CHECK_FALSE(params.isDynamicRuptureEnabled);
  CHECK_FALSE(params.isViscousFlowOn);
}

// ---------------------------------------------------------------------------
// readDRParameters: the drag of the roughness
// ---------------------------------------------------------------------------

TEST_CASE("readDRParameters takes the drag of the roughness with every law that has a strength" *
          doctest::test_suite("initializer")) {
  for (const int law : {16, 2, 6, 1058, 3, 4, 7, 103}) {
    for (const bool given : {false, true}) {
      CAPTURE(law);
      CAPTURE(given);
      // with what some of the laws need
      YAML::Node node = YAML::Load(R"(
        dynamicrupture:
          modelfilename: fault.yaml
          pc_vstar: 1.0
          pc_prakashlength: 0.2
          rs_f0: 0.6
          rs_b: 0.012
          rs_sr0: 1.0e-6
          rs_inisliprate1: 1.0e-12
          rs_inisliprate2: 0.0
          rs_muw: 0.2
      )");
      node["dynamicrupture"]["fl"] = law;
      if (given) {
        node["dynamicrupture"]["roughnessdrag"] = 1;
      }
      ParameterReader reader(node, "", false);
      const auto params = readDRParameters(
          &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

      CHECK(params.isDynamicRuptureEnabled);
      CHECK(params.isRoughnessDragOn == given);
    }
  }
}

TEST_CASE("readDRParameters needs no drag of the roughness without a fault" *
          doctest::test_suite("initializer")) {
  // a law without a strength, which is an error if there is a fault
  const YAML::Node node = YAML::Load(R"(
    dynamicrupture:
      fl: 0
      roughnessdrag: 1
  )");
  ParameterReader reader(node, "", false);
  const auto params = readDRParameters(
      &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

  CHECK_FALSE(params.isDynamicRuptureEnabled);
  CHECK_FALSE(params.isRoughnessDragOn);
}

// ---------------------------------------------------------------------------
// readDRParameters: faults that open
// ---------------------------------------------------------------------------

TEST_CASE("readDRParameters takes the opening with slip weakening and with rate and state" *
          doctest::test_suite("initializer")) {
  for (const int law : {16, 2, 3, 4, 7, 103}) {
    for (const bool given : {false, true}) {
      CAPTURE(law);
      CAPTURE(given);
      // with what some of the laws need
      YAML::Node node = YAML::Load(R"(
        dynamicrupture:
          modelfilename: fault.yaml
          rs_f0: 0.6
          rs_b: 0.012
          rs_sr0: 1.0e-6
          rs_inisliprate1: 1.0e-12
          rs_inisliprate2: 0.0
          rs_muw: 0.2
      )");
      node["dynamicrupture"]["fl"] = law;
      if (given) {
        node["dynamicrupture"]["faultopening"] = 1;
      }
      ParameterReader reader(node, "", false);
      const auto params = readDRParameters(
          &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

      CHECK(params.isDynamicRuptureEnabled);
      CHECK(params.isOpeningOn == given);
    }
  }
}

TEST_CASE("readDRParameters takes the opening with a shear zone that heats, dilates and flows" *
          doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    dynamicrupture:
      fl: 103
      modelfilename: fault.yaml
      rs_f0: 0.6
      rs_b: 0.012
      rs_sr0: 1.0e-6
      rs_inisliprate1: 1.0e-12
      rs_inisliprate2: 0.0
      rs_muw: 0.2
      thermalpress: 1
      tp_initemp: 483.15
      tp_inipressure: -1.0e7
      tp_thermaldiffusivity: 1.0e-6
      tp_heatcapacity: 2.7e6
      tp_undrainedtpresponse: 0.1e6
      dilatancy: 1
      dil_storage: 1.0e-10
      dil_referencesliprate: 1.0e-6
      viscousflow: 1
      flow_referencesliprate: 1.0
      faultopening: 1
  )");
  ParameterReader reader(node, "", false);
  const auto params = readDRParameters(
      &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

  CHECK(params.isOpeningOn);
  CHECK(params.isThermalPressureOn);
  CHECK(params.isDilatancyOn);
  CHECK(params.isViscousFlowOn);
}

TEST_CASE("readDRParameters needs no opening without a fault" *
          doctest::test_suite("initializer")) {
  // a law without a strength, which is an error if there is a fault
  const YAML::Node node = YAML::Load(R"(
    dynamicrupture:
      fl: 0
      faultopening: 1
  )");
  ParameterReader reader(node, "", false);
  const auto params = readDRParameters(
      &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

  CHECK_FALSE(params.isDynamicRuptureEnabled);
  CHECK_FALSE(params.isOpeningOn);
}

// ---------------------------------------------------------------------------
// readDRParameters: the normal stress that the strength takes
// ---------------------------------------------------------------------------

TEST_CASE("readDRParameters takes the normal stress of the strength with every law that has one" *
          doctest::test_suite("initializer")) {
  using Choice = dr::misc::StrengthNormalStress;
  const std::vector<std::pair<std::string, Choice>> choices{
      {"", Choice::Point},
      {"'point'", Choice::Point},
      {"'average'", Choice::Average},
      {"'linear'", Choice::Linear},
  };
  for (const int law : {16, 2, 6, 1058, 3, 4, 7, 103}) {
    CAPTURE(law);
    for (const auto& choice : choices) {
      const std::string& text = choice.first;
      CAPTURE(text);
      // with what some of the laws need
      YAML::Node node = YAML::Load(R"(
        dynamicrupture:
          modelfilename: fault.yaml
          pc_vstar: 1.0
          pc_prakashlength: 0.2
          rs_f0: 0.6
          rs_b: 0.012
          rs_sr0: 1.0e-6
          rs_inisliprate1: 1.0e-12
          rs_inisliprate2: 0.0
          rs_muw: 0.2
      )");
      node["dynamicrupture"]["fl"] = law;
      if (!text.empty()) {
        node["dynamicrupture"]["strengthnormalstress"] = YAML::Load(text);
        node["dynamicrupture"]["strengthnormalstressweightexponent"] = 2;
      }
      ParameterReader reader(node, "", false);
      const auto params = readDRParameters(
          &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

      CHECK(params.isDynamicRuptureEnabled);
      CHECK(params.strengthNormalStress == choice.second);
      CHECK(params.strengthNormalStressWeightExponent == (text.empty() ? 0 : 2));
    }
  }
}

TEST_CASE("readDRParameters needs no normal stress of the strength without a fault" *
          doctest::test_suite("initializer")) {
  // a law without a strength, which is an error with a fit if there is a fault
  const YAML::Node node = YAML::Load(R"(
    dynamicrupture:
      fl: 0
      strengthnormalstress: linear
  )");
  ParameterReader reader(node, "", false);
  const auto params = readDRParameters(
      &reader, RunConfigs{.config = defaultConfig(), .groupConfigs = {}, .simulationCount = 1});

  CHECK_FALSE(params.isDynamicRuptureEnabled);
  CHECK(params.strengthNormalStress == dr::misc::StrengthNormalStress::Point);
}

} // namespace seissol::unit_test
