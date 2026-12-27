// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DynamicRupture/FrictionLaws/TPCommon.h"
#include "TestHelper.h"

#include <cmath>
#include <type_traits>

namespace seissol::unit_test {

TEST_CASE_TEMPLATE("Thermal pressurization tells diffusivities apart", RealT, float, double) {
  using dr::friction_law::tp::diffusivitiesDiffer;
  const auto thermal = static_cast<RealT>(1.0e-6);

  // no pressure can be computed from equal diffusivities, and hardly one from neighboring values
  CHECK_FALSE(diffusivitiesDiffer(thermal, thermal));
  CHECK_FALSE(diffusivitiesDiffer(std::nextafter(thermal, static_cast<RealT>(1)), thermal));
  CHECK_FALSE(diffusivitiesDiffer(std::nextafter(thermal, static_cast<RealT>(0)), thermal));

  // 20 per cent apart, on either side, is far enough in any precision, one per cent in double only
  CHECK(diffusivitiesDiffer(static_cast<RealT>(1.2e-6), thermal));
  CHECK(diffusivitiesDiffer(static_cast<RealT>(0.8e-6), thermal));
  constexpr bool Double = std::is_same_v<RealT, double>;
  CHECK(diffusivitiesDiffer(static_cast<RealT>(1.01e-6), thermal) == Double);
  CHECK(diffusivitiesDiffer(static_cast<RealT>(0.99e-6), thermal) == Double);
  // TPV105, and a fault that conducts heat better than fluid
  CHECK(diffusivitiesDiffer(static_cast<RealT>(4.0e-4), thermal));
  CHECK(diffusivitiesDiffer(static_cast<RealT>(1.0e-7), thermal));
}

} // namespace seissol::unit_test
