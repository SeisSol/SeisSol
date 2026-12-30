// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_MONITORING_CRASHHINT_H_
#define SEISSOL_SRC_CORE_MONITORING_CRASHHINT_H_

namespace seissol::monitoring {

/**
 * @brief While one exists, the report of a crash ends with its text: what the run was doing, and
 * how it runs without that.
 *
 * It is for calls into a library that SeisSol does not control, and that a run can do without. The
 * crash still ends the run: a library that is left in the middle of a call may hold locks, and the
 * run would wait for them, at the latest when it ends.
 */
class CrashHint {
  public:
  //! @brief The program has to hold @p text for as long as it runs, as it does a literal.
  explicit CrashHint(const char* text);
  ~CrashHint();

  CrashHint(const CrashHint&) = delete;
  CrashHint(CrashHint&&) = delete;
  auto operator=(const CrashHint&) = delete;
  auto operator=(CrashHint&&) = delete;

  private:
  const char* outer_;
};

//! @brief Writes the text of the hint made last, of those that exist, to the standard error.
//! Async-signal-safe.
void writeCrashHint();

} // namespace seissol::monitoring

#endif // SEISSOL_SRC_CORE_MONITORING_CRASHHINT_H_
