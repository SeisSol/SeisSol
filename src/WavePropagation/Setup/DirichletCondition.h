// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_DIRICHLETCONDITION_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_DIRICHLETCONDITION_H_

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Real.h"
#include "Core/Data/DataReader.h"

#include <cstddef>
#include <memory>
#include <set>
#include <string>
#include <vector>

namespace seissol::initializer {

/**
 * The frame the affine boundary condition is stated in. Global is the default; face-aligned
 * lets a condition be stated in terms of the face normal, which a condition that mirrors or
 * fixes a direction needs on a boundary that is not axis-aligned.
 */
enum class BoundaryFrame { Global, FaceAligned };

/// The terms among `supplied`, those that a model of a condition states, that relate no quantities
/// of a medium of the configurations `configs`, and how they are to be named; empty if there are
/// none.
std::string misnamedBoundaryTerms(const std::set<std::string>& supplied,
                                  const std::vector<ConfigId>& configs);

/// A Dirichlet condition as a model (an easi file) states it: the state behind a face is A q + b,
/// where q is the state in the cell. The model names the entries of A `map_{to}_{from}` and those
/// of b `const_{to}`, by the quantities of the medium; the entries that it leaves out are those of
/// the identity and zero. Its parameter `frame` says whether they hold in global coordinates (0,
/// the default) or in face-aligned ones (1).
class DirichletCondition {
  public:
  /// The condition that `model` states, in a run whose cells compute in the configurations
  /// `configs`.
  DirichletCondition(std::unique_ptr<data::DataReader> model, const std::vector<ConfigId>& configs);

  DirichletCondition() = default;

  /// Samples the condition at the barycenter of a face of a cell of the configuration `Cfg`, for
  /// the fused simulations `simulations` of the cell, which take it: their constant terms are those
  /// of the condition, while the map is one for all fused simulations of the cell. A cell takes the
  /// terms between the quantities of its own medium.
  template <typename Cfg>
  [[nodiscard]] BoundaryFrame query(const double* barycenter,
                                    Real<Cfg>* mapTermsData,
                                    Real<Cfg>* constantTermsData,
                                    const std::vector<std::size_t>& simulations) const;

  private:
  std::unique_ptr<data::DataReader> model_;
  // the terms the model states, and those that no medium of the run has (see
  // misnamedBoundaryTerms)
  std::set<std::string> supplied_;
  std::string misnamed_;
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_DIRICHLETCONDITION_H_
