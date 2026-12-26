// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_SETUP_CONSTANTTERMS_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_SETUP_CONSTANTTERMS_H_

#include "Core/Data/DataReader.h"
#include "Core/Data/DataTable.h"

#include <cstddef>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace seissol::unit_test {

/// A model whose terms are constants, the same ones at every point.
class ConstantTerms : public data::DataReader {
  public:
  explicit ConstantTerms(std::map<std::string, double> terms) : terms_(std::move(terms)) {
    names_.reserve(terms_.size());
    for (const auto& term : terms_) {
      names_.push_back(term.first);
    }
  }

  const std::vector<std::string>& inputVars() override { return inputs_; }
  const std::vector<std::string>& outputVars() override { return names_; }
  void prepare(const data::DataTable& /*table*/) override {}
  void call(const data::DataTable& table) override {
    for (const auto& entry : table.dataEntries()) {
      if (entry.direction != data::Direction::In) {
        for (std::size_t point = 0; point < table.numPoints(); ++point) {
          entry.setValueAs(point, terms_.at(entry.name));
        }
      }
    }
  }

  private:
  std::map<std::string, double> terms_;
  std::vector<std::string> inputs_{"x", "y", "z"};
  std::vector<std::string> names_;
};

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_SETUP_CONSTANTTERMS_H_
