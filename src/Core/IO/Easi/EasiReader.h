// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_IO_EASI_EASIREADER_H_
#define SEISSOL_SRC_CORE_IO_EASI_EASIREADER_H_

#include "Core/Data/DataReader.h"
#include "Core/IO/Easi/EasiContext.h"

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace easi {
class Component;
class AsagiReader;
class YAMLParser;
} // namespace easi

namespace seissol::data {

/**
    Reads data through an easi file.
 */
class EasiReader : public DataReader {
  public:
  /// The most points that easi gets at once. easi counts the coordinates of its points with 32
  /// bits, and they are copied as double.
  static constexpr std::size_t CallBatchSize = std::size_t{1} << 20;

  ~EasiReader() override;

  /// Reads through the model of the easi file `script` with the dimensions `inVars`; it opens the
  /// files of ASAGI that the model names as `context` says.
  EasiReader(const std::string& script,
             const std::vector<std::string>& inVars,
             const EasiContext& context);

  /// Reads through the model of the easi file `script`, parsed already with the dimensions
  /// `inVars` (e.g. by a check that reports what does not parse rather than stopping).
  EasiReader(std::unique_ptr<easi::Component> component,
             std::string script,
             const std::vector<std::string>& inVars);

  const std::vector<std::string>& inputVars() override { return inVars_; }

  const std::vector<std::string>& outputVars() override { return outVars_; }

  void prepare(const DataTable& /*table*/) override {}

  /**
      The actual call. Should be optimized for dispatches in SIMD environments.
      */
  void call(const DataTable& table) override;

  /// The most points that easi gets at once.
  [[nodiscard]] static std::size_t batchSize();

  private:
  std::unique_ptr<easi::Component> components_;
  std::unique_ptr<easi::AsagiReader> asagiReader_;
  std::unique_ptr<easi::YAMLParser> parser_;

  std::vector<std::string> inVars_;
  std::vector<std::string> outVars_;

  std::string script_;
};

} // namespace seissol::data
#endif // SEISSOL_SRC_CORE_IO_EASI_EASIREADER_H_
