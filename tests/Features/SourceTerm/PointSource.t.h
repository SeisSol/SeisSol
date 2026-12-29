// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Config.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Core/Common/Typedefs.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Features/SourceTerm/Physics/PointSource.h"
#include "Features/SourceTerm/Typedefs.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "TestHelper.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <vector>

namespace seissol::unit_test {

TEST_CASE_TEMPLATE("Transform moment tensor" * doctest::test_suite("sourceterm"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using real = Real<Cfg>;
  constexpr double Epsilon = 100 * std::numeric_limits<real>::epsilon();

  // the acoustic and the viscoacoustic material carry a single isotropic stress, the pressure,
  // so only the first diagonal entry of the moment tensor makes it into the source
  constexpr bool ScalarStress = model::MaterialOf<Cfg>::TractionComponents == 1;

  // strike = dip = rake = pi / 3
  double strike = M_PI / 3.0;
  double dip = M_PI / 3.0;
  double rake = M_PI / 3.0;

  // M_xy = M_yx = 1, others are zero
  const double localMomentTensorXY[3][3] = {
      {0.0, 1.0, 0.0},
      {1.0, 0.0, 0.0},
      {0.0, 0.0, 0.0},
  };
  const double localSolidVelocityComponent[3] = {0.0, 0.0, 0.0};
  const double localPressureComponent = 0.0;
  const double localFluidVelocityComponent[3] = {0.0, 0.0, 0.0};

  auto momentTensor = seissol::memory::AlignedArray<real, tensor::update<Cfg>::Size>{};

  seissol::sourceterm::transformMomentTensor<Cfg>(localMomentTensorXY,
                                                  localSolidVelocityComponent,
                                                  localPressureComponent,
                                                  localFluidVelocityComponent,
                                                  strike,
                                                  dip,
                                                  rake,
                                                  momentTensor.data());

  // Compare to hand-computed reference solution
  CHECK(momentTensor[0] == AbsApprox(-5.0 * std::sqrt(3.0) / 32.0).epsilon(Epsilon));
  if (!ScalarStress) {
    CHECK(momentTensor[1] == AbsApprox(-7.0 * std::sqrt(3.0) / 32.0).epsilon(Epsilon));
    CHECK(momentTensor[2] == AbsApprox(3.0 * std::sqrt(3.0) / 8.0).epsilon(Epsilon));
    CHECK(momentTensor[3] == AbsApprox(19.0 / 32.0).epsilon(Epsilon));
    CHECK(momentTensor[4] == AbsApprox(-9.0 / 16.0).epsilon(Epsilon));
    CHECK(momentTensor[5] == AbsApprox(-std::sqrt(3.0) / 16.0).epsilon(Epsilon));
    CHECK(momentTensor[6] == 0);
    CHECK(momentTensor[7] == 0);
    CHECK(momentTensor[8] == 0);
  } else {
    CHECK(momentTensor[1] == 0);
    CHECK(momentTensor[2] == 0);
    CHECK(momentTensor[3] == 0);
  }

  // strike = dip = rake = pi / 3
  strike = -1.349886940156521;
  dip = 3.034923466331855;
  rake = 0.725404224946106;

  // Random M
  const double localMomentTensorXZ[3][3] = {
      {1.833885014595086, -0.970040810572334, 0.602398893453385},
      {-0.970040810572334, -1.307688296305273, 1.572402458710038},
      {0.602398893453385, 1.572402458710038, 2.769437029884877},
  };

  seissol::sourceterm::transformMomentTensor<Cfg>(localMomentTensorXZ,
                                                  localSolidVelocityComponent,
                                                  localPressureComponent,
                                                  localFluidVelocityComponent,
                                                  strike,
                                                  dip,
                                                  rake,
                                                  momentTensor.data());

  // Compare to hand-computed reference solution
  CHECK(momentTensor[0] == AbsApprox(-0.415053502680640).epsilon(Epsilon));
  if (!ScalarStress) {
    CHECK(momentTensor[1] == AbsApprox(0.648994284092410).epsilon(Epsilon));
    CHECK(momentTensor[2] == AbsApprox(3.061692966762920).epsilon(Epsilon));
    CHECK(momentTensor[3] == AbsApprox(1.909053142737053).epsilon(Epsilon));
    CHECK(momentTensor[4] == AbsApprox(0.677535767462651).epsilon(Epsilon));
    CHECK(momentTensor[5] == AbsApprox(-1.029826812214912).epsilon(Epsilon));
    CHECK(momentTensor[6] == 0.0);
    CHECK(momentTensor[7] == 0.0);
    CHECK(momentTensor[8] == 0.0);
  } else {
    CHECK(momentTensor[1] == 0);
    CHECK(momentTensor[2] == 0);
    CHECK(momentTensor[3] == 0);
  }
}

TEST_CASE_TEMPLATE("Transform moment tensor into the quantity layout" *
                       doctest::test_suite("sourceterm"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using real = Real<Cfg>;
  using MaterialT = model::MaterialOf<Cfg>;

  // the memory variables share the quantity axis with the other quantities in the fused layout only
  constexpr bool Split = Cfg::Solver == SolverType::LinearCKAnelastic;
  static_assert(tensor::update<Cfg>::Size ==
                    (Split ? MaterialT::NumElasticQuantities : MaterialT::NumQuantities),
                "The point source update has to span the quantity axis of Q.");

  constexpr auto Family = MaterialT::Type;
  constexpr bool AcousticFamily =
      Family == model::MaterialType::Acoustic || Family == model::MaterialType::Viscoacoustic;
  constexpr bool Poroelastic = Family == model::MaterialType::Poroelastic;

  // the sources lie back to back in one buffer, so nothing behind the update may be touched
  constexpr std::size_t Guard = 16;
  constexpr real Sentinel = 12345;
  auto buffer = std::array<real, tensor::update<Cfg>::Size + Guard>{};
  buffer.fill(Sentinel);

  const double localSolidVelocityComponent[3] = {7.0, 8.0, 9.0};
  const double localPressureComponent = 10.0;
  const double localFluidVelocityComponent[3] = {11.0, 12.0, 13.0};

  SUBCASE("every entry lands on its quantity") {
    const double localMomentTensor[3][3] = {
        {1.0, 4.0, 6.0},
        {4.0, 2.0, 5.0},
        {6.0, 5.0, 3.0},
    };

    // strike = dip = rake = 0 is the identity rotation, so every input arrives exactly
    seissol::sourceterm::transformMomentTensor<Cfg>(localMomentTensor,
                                                    localSolidVelocityComponent,
                                                    localPressureComponent,
                                                    localFluidVelocityComponent,
                                                    0.0,
                                                    0.0,
                                                    0.0,
                                                    buffer.data());

    // Spelled out per material family on purpose, instead of being derived from the quantity
    // groups the implementation reads. The array has room for every index named below in any
    // configuration; the memory variables of a fused layout stay zero.
    auto expected = std::array<real, tensor::update<Cfg>::Size + Guard>{};
    std::fill(expected.begin() + tensor::update<Cfg>::Size, expected.end(), Sentinel);
    if constexpr (AcousticFamily) {
      // (pprime, v1, v2, v3); the pressure takes M_xx only
      expected[0] = 1.0;
      expected[1] = 7.0;
      expected[2] = 8.0;
      expected[3] = 9.0;
    } else {
      // (s_xx, s_yy, s_zz, s_xy, s_yz, s_xz, v1, v2, v3)
      expected[0] = 1.0;
      expected[1] = 2.0;
      expected[2] = 3.0;
      expected[3] = 4.0;
      expected[4] = 5.0;
      expected[5] = 6.0;
      expected[6] = 7.0;
      expected[7] = 8.0;
      expected[8] = 9.0;
      if constexpr (Poroelastic) {
        // (p, v1_f, v2_f, v3_f)
        expected[9] = 10.0;
        expected[10] = 11.0;
        expected[11] = 12.0;
        expected[12] = 13.0;
      }
    }

    for (std::size_t i = 0; i < buffer.size(); ++i) {
      CAPTURE(i);
      CHECK(buffer[i] == expected[i]);
    }
  }

  SUBCASE("the forces are rotated") {
    constexpr double Epsilon = 100 * std::numeric_limits<real>::epsilon();
    const double localMomentTensor[3][3] = {
        {0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0},
    };

    // strike = pi / 2 maps (x, y, z) to (y, -x, z)
    seissol::sourceterm::transformMomentTensor<Cfg>(localMomentTensor,
                                                    localSolidVelocityComponent,
                                                    localPressureComponent,
                                                    localFluidVelocityComponent,
                                                    M_PI / 2.0,
                                                    0.0,
                                                    0.0,
                                                    buffer.data());

    constexpr std::size_t VelocityOffset = AcousticFamily ? 1 : 6;
    CHECK(buffer[VelocityOffset + 0] == AbsApprox(8.0).epsilon(Epsilon));
    CHECK(buffer[VelocityOffset + 1] == AbsApprox(-7.0).epsilon(Epsilon));
    CHECK(buffer[VelocityOffset + 2] == AbsApprox(9.0).epsilon(Epsilon));
    if constexpr (Poroelastic) {
      CHECK(buffer[10] == AbsApprox(12.0).epsilon(Epsilon));
      CHECK(buffer[11] == AbsApprox(-11.0).epsilon(Epsilon));
      CHECK(buffer[12] == AbsApprox(13.0).epsilon(Epsilon));
    }
    for (std::size_t i = tensor::update<Cfg>::Size; i < buffer.size(); ++i) {
      CAPTURE(i);
      CHECK(buffer[i] == Sentinel);
    }
  }
}

TEST_CASE_TEMPLATE("What a source raises the stress by, in the quantities of a cell" *
                       doctest::test_suite("sourceterm"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using real = Real<Cfg>;
  using MaterialT = model::MaterialOf<Cfg>;

  auto rates = std::array<real, tensor::update<Cfg>::Size>{};
  for (std::size_t i = 0; i < rates.size(); ++i) {
    rates[i] = static_cast<real>((i % 2 == 0 ? 1.0e6 : -0.7e6) * (static_cast<double>(i) + 1.5));
  }
  const auto moment = rates;

  if constexpr (MaterialT::Type == model::MaterialType::Damage) {
    // the strain whose undamaged stress is the moment; nothing else changes
    constexpr double Lambda = 3.0e10;
    constexpr double Mu = 2.5e10;
    MaterialT material{};
    material.lambda0 = Lambda;
    material.mu0 = Mu;
    seissol::sourceterm::stressToQuantities<Cfg>(material, rates.data());
    const double volumetric = Lambda * (static_cast<double>(rates[0]) + rates[1] + rates[2]);
    for (std::size_t i = 0; i < 6; ++i) {
      CAPTURE(i);
      const double stress = 2.0 * Mu * rates[i] + (i < 3 ? volumetric : 0.0);
      CHECK(stress ==
            doctest::Approx(moment[i]).epsilon(100 * std::numeric_limits<real>::epsilon()));
    }
    for (std::size_t i = 6; i < rates.size(); ++i) {
      CAPTURE(i);
      CHECK(rates[i] == moment[i]);
    }
  } else {
    seissol::sourceterm::stressToQuantities<Cfg>(MaterialT{}, rates.data());
    for (std::size_t i = 0; i < rates.size(); ++i) {
      CAPTURE(i);
      CHECK(rates[i] == moment[i]);
    }
  }
}

TEST_CASE_TEMPLATE("A copy of the point sources holds all of the original" *
                       doctest::test_suite("sourceterm"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using real = Real<Cfg>;
  using PointSources = seissol::sourceterm::PointSources<Cfg>;

  // the constructor that brings the sources of a cluster into the memory of a device; here, the
  // copy stays on the host to be read
  constexpr auto Host = seissol::memory::Memkind::Standard;

  auto sources = PointSources(Host);
  sources.numberOfSources = 2;
  sources.mInvJInvPhisAtSources.resize(2);
  std::fill(sources.mInvJInvPhisAtSources[0].begin(), sources.mInvJInvPhisAtSources[0].end(), 1);
  std::fill(sources.mInvJInvPhisAtSources[1].begin(), sources.mInvJInvPhisAtSources[1].end(), 2);
  sources.simulationIndex = {std::vector<std::uint32_t>{0, 1}, Host};
  sources.tensor = {std::vector<real>{1, 2, 3, 4}, Host};
  sources.onsetTime = {std::vector<double>{0.5, 1.5}, Host};
  sources.samplingInterval = {std::vector<double>{0.25, 0.125}, Host};
  sources.sampleRange = {std::vector<std::size_t>{0, 1, 2}, Host};
  sources.sampleOffsets = {std::vector<std::size_t>{0, 3, 5}, Host};
  sources.sample = {std::vector<real>{5, 6, 7, 8, 9}, Host};

  const auto copy = PointSources(sources, Host);

  const auto same = [](const auto& left, const auto& right) {
    return std::equal(left.begin(), left.end(), right.begin(), right.end());
  };
  CHECK(copy.numberOfSources == 2);
  REQUIRE(copy.mInvJInvPhisAtSources.size() == 2);
  CHECK(same(copy.mInvJInvPhisAtSources[0], sources.mInvJInvPhisAtSources[0]));
  CHECK(same(copy.mInvJInvPhisAtSources[1], sources.mInvJInvPhisAtSources[1]));
  CHECK(same(copy.simulationIndex, sources.simulationIndex));
  CHECK(same(copy.tensor, sources.tensor));
  CHECK(same(copy.onsetTime, sources.onsetTime));
  CHECK(same(copy.samplingInterval, sources.samplingInterval));
  CHECK(same(copy.sampleRange, sources.sampleRange));
  CHECK(same(copy.sampleOffsets, sources.sampleOffsets));
  CHECK(same(copy.sample, sources.sample));
}

} // namespace seissol::unit_test
