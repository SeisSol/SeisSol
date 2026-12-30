// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_READER_SCRIPTING_EASIREADER_H_
#define SEISSOL_SRC_READER_SCRIPTING_EASIREADER_H_

#include "Reader/Scripting/DataReader.h"

#include <memory>
#include <string>
#include <vector>

namespace easi {
class Component;
class AsagiReader;
class YAMLParser;
} // namespace easi

namespace seissol::reader::scripting {

/**
    Reads data through an easi file. In a build without easi, making one ends the run.
 */
class EasiReader : public DataReader {
  public:
  /// Whether this build has easi; without it, an easi file has to be one that the easi walker
  /// translates (see buildReader()).
#ifdef USE_EASI
  static constexpr bool Available = true;
#else
  static constexpr bool Available = false;
#endif

  ~EasiReader() override;

  EasiReader(const std::string& script, const std::vector<std::string>& inVars);

  const std::vector<std::string>& inputVars() override { return inVars_; }

  const std::vector<std::string>& outputVars() override { return outVars_; }

  void prepare(const scripting::DataTable& /*table*/) override {}

  /**
      The actual call. Should be optimized for dispatches in SIMD environments.
      */
  void call(const scripting::DataTable& table) override;

  private:
#ifdef USE_EASI
  std::unique_ptr<easi::Component> components_;
  std::unique_ptr<easi::AsagiReader> asagiReader_;
  std::unique_ptr<easi::YAMLParser> parser_;
#endif

  std::vector<std::string> inVars_;
  std::vector<std::string> outVars_;

  std::string script_;
};

} // namespace seissol::reader::scripting
#endif // SEISSOL_SRC_READER_SCRIPTING_EASIREADER_H_
