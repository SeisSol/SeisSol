// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Equations/Datastructures.h"
#include "Memory/MemoryAllocator.h"
#include "Model/CommonDatastructures.h"
#include "SourceTerm/PointSource.h"
#include "SourceTerm/Typedefs.h"
#include "TestHelper.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace seissol::unit_test {

TEST_CASE("Transform moment tensor") {
  constexpr double Epsilon = 100 * std::numeric_limits<real>::epsilon();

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

  auto momentTensor = seissol::memory::AlignedArray<real, tensor::update::Size>{};

  seissol::sourceterm::transformMomentTensor(localMomentTensorXY,
                                             localSolidVelocityComponent,
                                             localPressureComponent,
                                             localFluidVelocityComponent,
                                             strike,
                                             dip,
                                             rake,
                                             momentTensor.data());

  // Compare to hand-computed reference solution
  REQUIRE(momentTensor[0] == AbsApprox(-5.0 * std::sqrt(3.0) / 32.0).epsilon(Epsilon));
  if (model::MaterialT::Type != model::MaterialType::Acoustic) {
    REQUIRE(momentTensor[1] == AbsApprox(-7.0 * std::sqrt(3.0) / 32.0).epsilon(Epsilon));
    REQUIRE(momentTensor[2] == AbsApprox(3.0 * std::sqrt(3.0) / 8.0).epsilon(Epsilon));
    REQUIRE(momentTensor[3] == AbsApprox(19.0 / 32.0).epsilon(Epsilon));
    REQUIRE(momentTensor[4] == AbsApprox(-9.0 / 16.0).epsilon(Epsilon));
    REQUIRE(momentTensor[5] == AbsApprox(-std::sqrt(3.0) / 16.0).epsilon(Epsilon));
    REQUIRE(momentTensor[6] == 0);
    REQUIRE(momentTensor[7] == 0);
    REQUIRE(momentTensor[8] == 0);
  } else {
    REQUIRE(momentTensor[1] == 0);
    REQUIRE(momentTensor[2] == 0);
    REQUIRE(momentTensor[3] == 0);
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

  seissol::sourceterm::transformMomentTensor(localMomentTensorXZ,
                                             localSolidVelocityComponent,
                                             localPressureComponent,
                                             localFluidVelocityComponent,
                                             strike,
                                             dip,
                                             rake,
                                             momentTensor.data());

  // Compare to hand-computed reference solution
  REQUIRE(momentTensor[0] == AbsApprox(-0.415053502680640).epsilon(Epsilon));
  if (model::MaterialT::Type != model::MaterialType::Acoustic) {
    REQUIRE(momentTensor[1] == AbsApprox(0.648994284092410).epsilon(Epsilon));
    REQUIRE(momentTensor[2] == AbsApprox(3.061692966762920).epsilon(Epsilon));
    REQUIRE(momentTensor[3] == AbsApprox(1.909053142737053).epsilon(Epsilon));
    REQUIRE(momentTensor[4] == AbsApprox(0.677535767462651).epsilon(Epsilon));
    REQUIRE(momentTensor[5] == AbsApprox(-1.029826812214912).epsilon(Epsilon));
    REQUIRE(momentTensor[6] == 0.0);
    REQUIRE(momentTensor[7] == 0.0);
    REQUIRE(momentTensor[8] == 0.0);
  } else {
    REQUIRE(momentTensor[1] == 0);
    REQUIRE(momentTensor[2] == 0);
    REQUIRE(momentTensor[3] == 0);
  }
}

TEST_CASE("A copy of the point sources holds all of the original") {
  using PointSources = seissol::sourceterm::PointSources;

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
  REQUIRE(copy.numberOfSources == 2);
  REQUIRE(copy.mInvJInvPhisAtSources.size() == 2);
  REQUIRE(same(copy.mInvJInvPhisAtSources[0], sources.mInvJInvPhisAtSources[0]));
  REQUIRE(same(copy.mInvJInvPhisAtSources[1], sources.mInvJInvPhisAtSources[1]));
  REQUIRE(same(copy.simulationIndex, sources.simulationIndex));
  REQUIRE(same(copy.tensor, sources.tensor));
  REQUIRE(same(copy.onsetTime, sources.onsetTime));
  REQUIRE(same(copy.samplingInterval, sources.samplingInterval));
  REQUIRE(same(copy.sampleRange, sources.sampleRange));
  REQUIRE(same(copy.sampleOffsets, sources.sampleOffsets));
  REQUIRE(same(copy.sample, sources.sample));
}

} // namespace seissol::unit_test
