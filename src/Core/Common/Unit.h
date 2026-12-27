// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_COMMON_UNIT_H_
#define SEISSOL_SRC_CORE_COMMON_UNIT_H_

#include <cmath>
#include <cstdint>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

namespace seissol {

std::string formatInteger(uint64_t value);

/// Prints values of a unit for the log: with a prefix that keeps the number short (k, M, ..., or
/// Ki, Mi, ... if `binary`), or in scientific notation.
struct SIUnit {
  public:
  SIUnit(std::string unit, bool binary);

  /// The time `value`, in seconds, as days, hours, minutes and seconds.
  [[nodiscard]] std::string formatTime(double value, bool exact = true, int digits = 4) const;

  [[nodiscard]] std::string
      formatPrefix(double value, std::optional<double> error = {}, int digits = 4) const;

  [[nodiscard]] std::string
      formatScientific(double value, std::optional<double> error = {}, int digits = 4) const;

  private:
  std::string unit_;
  bool binary_;
};

const inline SIUnit UnitTime = SIUnit("s", false);
const inline SIUnit UnitFlop = SIUnit("FLOP", false);
const inline SIUnit UnitFlopPerS = SIUnit("FLOP/s", false);
const inline SIUnit UnitEnergy = SIUnit("J", false);
const inline SIUnit UnitPower = SIUnit("W", false);
const inline SIUnit UnitMoment = SIUnit("Nm", false);
const inline SIUnit UnitMomentum = SIUnit("Ns", false);
const inline SIUnit UnitScalar = SIUnit("", false);
const inline SIUnit UnitByte = SIUnit("B", true);
const inline SIUnit UnitBytePerS = SIUnit("B/s", true);
} // namespace seissol

#endif // SEISSOL_SRC_CORE_COMMON_UNIT_H_
