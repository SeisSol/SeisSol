// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_MONITORING_UNIT_H_
#define SEISSOL_SRC_MONITORING_UNIT_H_

#include <cmath>
#include <cstdint>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace seissol {

std::string formatInteger(uint64_t value);

struct SIUnit {
  public:
  /// Keeps no copy of `unit`: a literal.
  constexpr SIUnit(std::string_view unit, bool binary) : unit_(unit), binary_(binary) {}

  [[nodiscard]] std::string formatTime(double value, bool exact = true, int digits = 4) const;

  [[nodiscard]] std::string
      formatPrefix(double value, std::optional<double> error = {}, int digits = 4) const;

  [[nodiscard]] std::string
      formatScientific(double value, std::optional<double> error = {}, int digits = 4) const;

  private:
  std::string_view unit_;
  bool binary_;
};

// constexpr, so that a file which includes this header, but formats nothing, needs no symbol of
// Unit.cpp: the library of the device code is linked without it
inline constexpr SIUnit UnitTime = SIUnit("s", false);
inline constexpr SIUnit UnitFlop = SIUnit("FLOP", false);
inline constexpr SIUnit UnitFlopPerS = SIUnit("FLOP/s", false);
inline constexpr SIUnit UnitEnergy = SIUnit("J", false);
inline constexpr SIUnit UnitPower = SIUnit("W", false);
inline constexpr SIUnit UnitMoment = SIUnit("Nm", false);
inline constexpr SIUnit UnitMomentum = SIUnit("Ns", false);
inline constexpr SIUnit UnitScalar = SIUnit("", false);
inline constexpr SIUnit UnitByte = SIUnit("B", true);
inline constexpr SIUnit UnitBytePerS = SIUnit("B/s", true);
} // namespace seissol

#endif // SEISSOL_SRC_MONITORING_UNIT_H_
