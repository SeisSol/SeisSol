// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_EXPR_SDERIVLIBRARY_H_
#define SEISSOL_SRC_EXPR_SDERIVLIBRARY_H_

// The library of the full language of sderiv: modules a module imports by their names, `import
// stress`, whose definitions it reads as `stress.andersonian(...)`. Each is a module of the full
// language, of definitions and types only, and part of SeisSol, so that it is the same in every
// run of one version:
//
//   stress    the stress of a fault optimally oriented under friction, as easi's special
//             components compute it, to their bits: str_dip_slip_am, optimal, andersonian
//   rock      gassmann: the elastic material of a poroelastic one (De la Puente et al. 2008, (44))
//   rotation  matrix: the rotation of SeisSol's point sources by strike, dip and rake; rotate
//   motion    angles and rotated: the horizontal motion along every angle; rotd50 and gmrotd50 of
//             its largest values
//   signal    of a value over the calls, with states: last, peak, window (and shift, its step), the
//             Butterworth filters of the second order lowpass and highpass (and their first value
//             and step), and the high-pass without a shift of phase, zerophase and zerophase_peak,
//             for calls at a fixed interval

#include <map>
#include <string>

namespace seissol::expr {

/// The modules of the library, by name: their sources.
[[nodiscard]] const std::map<std::string, std::string>& libraryModules();

} // namespace seissol::expr

#endif // SEISSOL_SRC_EXPR_SDERIVLIBRARY_H_
