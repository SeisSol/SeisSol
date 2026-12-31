// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_EXPR_SUBNORMALNUMBERS_H_
#define SEISSOL_SRC_EXPR_SUBNORMALNUMBERS_H_

#include <cstdint>

namespace seissol::expr {

/// Keeps the subnormal numbers, those below the smallest normal one, in the thread it is made in,
/// for as long as it lives.
///
/// A program that is linked with -ffast-math, and one that icpx or nvc++ builds with its defaults,
/// tells the processor at its start to take them for zero, in every thread. The scripts would then
/// have other values than in another build, a record of them would not replay there, a device
/// kernel, which keeps them, would deviate from its reference, and an interval that the proofs
/// compute might leave out a value.
class SubnormalNumbers {
  public:
  SubnormalNumbers();
  ~SubnormalNumbers();
  SubnormalNumbers(const SubnormalNumbers&) = delete;
  SubnormalNumbers(SubnormalNumbers&&) = delete;
  SubnormalNumbers& operator=(const SubnormalNumbers&) = delete;
  SubnormalNumbers& operator=(SubnormalNumbers&&) = delete;

  private:
  /// what was set in the mode of the thread to take them for zero
  std::uint64_t flushing_{0};
};

} // namespace seissol::expr

#endif // SEISSOL_SRC_EXPR_SUBNORMALNUMBERS_H_
