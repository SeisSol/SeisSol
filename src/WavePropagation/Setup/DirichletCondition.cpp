// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#include "DirichletCondition.h"

#include "Config.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/DataTable.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <cassert>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

// The ghost cell state is an affine function of the interior state, given in global coordinates:
// q_ghost = A q_inside + b. The entries of A are named map_{to}_{from}, those of b const_{to},
// where the quantity names are the ones of the material at hand. Mirroring the x velocity at the
// ghost cell is therefore map_v1_v1: -1.
std::string constantTerm(const std::string& to) { return "const_" + to; }

std::string mapTerm(const std::string& to, const std::string& from) {
  auto name = "map_" + to;
  name += '_';
  name += from;
  return name;
}

} // namespace

std::string misnamedBoundaryTerms(const std::set<std::string>& supplied,
                                  const std::vector<ConfigId>& configs) {
  std::set<std::string> known{"frame"};
  // the names of the quantities of each medium of the run, once
  std::set<std::string> valid;
  for (const auto config : configs) {
    dispatchConfig(config, [&](auto cfg) {
      std::string names;
      for (const auto& to : model::MaterialOf<decltype(cfg)>::Quantities) {
        known.insert(constantTerm(to));
        for (const auto& from : model::MaterialOf<decltype(cfg)>::Quantities) {
          known.insert(mapTerm(to, from));
        }
        names += names.empty() ? "" : ", ";
        names += to;
      }
      valid.insert(names);
    });
  }

  std::string misnamed;
  for (const auto& term : supplied) {
    if (!known.contains(term)) {
      misnamed += misnamed.empty() ? "" : ", ";
      misnamed += term;
    }
  }
  if (misnamed.empty()) {
    return {};
  }
  misnamed += ", but no medium of the run has such a term. Terms are named map_{to}_{from} and "
              "const_{to}, where both names are quantities of the same medium: ";
  for (const auto& names : valid) {
    misnamed += names == *valid.begin() ? "" : "; or ";
    misnamed += names;
  }
  return misnamed;
}

DirichletCondition::DirichletCondition(std::unique_ptr<data::DataReader> model,
                                       const std::vector<ConfigId>& configs)
    : model_(std::move(model)),
      supplied_(model_ == nullptr ? std::set<std::string>{} : data::suppliedParameters(*model_)),
      misnamed_(misnamedBoundaryTerms(supplied_, configs)) {}

template <typename Cfg>
BoundaryFrame DirichletCondition::query(const double* barycenter,
                                        Real<Cfg>* mapTermsData,
                                        Real<Cfg>* constantTermsData,
                                        const std::vector<std::size_t>& simulations) const {
  using real = Real<Cfg>;
  if (model_ == nullptr) {
    logError() << "Model for easi-provided boundary is not initialized.";
  }
  if (!misnamed_.empty()) {
    logError() << "The boundary condition file supplies" << misnamed_ << ".";
  }
  assert(mapTermsData != nullptr);
  assert(constantTermsData != nullptr);
  assert(!simulations.empty());

  // The boundary condition is constant over the face, so it is sampled at the
  // face barycenter.
  data::DataTable table(1);
  table.bindViewConst("x", data::Direction::In, barycenter, 3, 0);
  table.bindViewConst("y", data::Direction::In, barycenter, 3, 1);
  table.bindViewConst("z", data::Direction::In, barycenter, 3, 2);
  table.bindConstant("group", std::int32_t{1});

  const auto& varNames = model::MaterialOf<Cfg>::Quantities;

  auto mapTerms = init::dirichletMapGlobal<Cfg>::view::create(mapTermsData);
  auto constantTerms = init::dirichletOffsetGlobal<Cfg>::view::create(constantTermsData);

  // a model supplies numbers, so the frame is stated as one: 0 for global, 1 for face-aligned.
  real frame = 0.0;
  if (supplied_.contains("frame")) {
    table.bindView("frame", data::Direction::Out, &frame);
  }

  for (size_t i = 0; i < varNames.size(); ++i) {
    const auto termName = constantTerm(varNames[i]);
    auto& term = multisim::multisimWrap<Cfg>(constantTerms, simulations.front(), i);
    if (supplied_.contains(termName)) {
      table.bindView(termName, data::Direction::Out, &term);
    } else {
      term = 0.0;
    }
  }
  for (size_t i = 0; i < varNames.size(); ++i) {
    for (size_t j = 0; j < varNames.size(); ++j) {
      const auto termName = mapTerm(varNames[i], varNames[j]);
      if (supplied_.contains(termName)) {
        table.bindView(termName, data::Direction::Out, &mapTerms(i, j));
      } else {
        // Default: Extrapolate
        mapTerms(i, j) = (i == j) ? 1.0 : 0.0;
      }
    }
  }

  data::evaluate(*model_, table, "Dirichlet BC data");

  if (frame != 0.0 && frame != 1.0) {
    logError() << "The boundary condition file supplies a frame of" << frame
               << "-- it has to be 0 for a condition stated in global coordinates, or 1 for one "
                  "stated in the face-aligned basis.";
  }

  // every fused simulation that takes the condition gets its constant terms
  for (const auto simulation : simulations) {
    for (size_t i = 0; i < varNames.size(); ++i) {
      multisim::multisimWrap<Cfg>(constantTerms, simulation, i) =
          multisim::multisimWrap<Cfg>(constantTerms, simulations.front(), i);
    }
  }

  return frame == 0.0 ? BoundaryFrame::Global : BoundaryFrame::FaceAligned;
}

#define SEISSOL_CONFIG_INSTANTIATE(Cfg)                                                            \
  template BoundaryFrame DirichletCondition::query<Cfg>(                                           \
      const double*, Real<Cfg>*, Real<Cfg>*, const std::vector<std::size_t>&) const;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_CONFIG_INSTANTIATE)
#undef SEISSOL_CONFIG_INSTANTIATE

} // namespace seissol::initializer
