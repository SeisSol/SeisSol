// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_DATA_PARAMETERREADER_H_
#define SEISSOL_SRC_CORE_DATA_PARAMETERREADER_H_

#include <exception>
#include <optional>
#include <sstream>
#include <string>
#include <unordered_set>
#include <utils/logger.h>
#include <utils/stringutils.h>
#include <vector>
#include <yaml-cpp/yaml.h>

namespace seissol::initializer::parameters {

// converts a string to lower case, and trims it.
inline void sanitize(std::string& input) {
  utils::StringUtils::trim(input);
  utils::StringUtils::toLower(input);
}

// TODO(David): maybe make the reader more tree-like (i.e. keep a central set on which nodes have
// been visited), and output all non-understood values at the end and not between sections

/// Reads the fields of the parameter file, or of one of its sections (see readSubNode()). It keeps
/// track of the fields that were looked at, and reports the given ones that SeisSol does not use
/// any more or does not know (see warnDeprecated() and warnUnknown()).
class ParameterReader {
  public:
  ParameterReader(const YAML::Node& node, std::string rootPath, bool empty);

  /// The value of `field`, if it is given. A bool is either a number, and true if that is positive,
  /// or what YAML takes for one, e.g. `true` or `no`.
  template <typename T>
  std::optional<T> read(const std::string& field) {
    if (hasField(field)) {
      return readUnsafe<T>(field);
    } else {
      return std::optional<T>();
    }
  }

  template <typename T>
  T readWithDefault(const std::string& field, const T& defaultValue) {
    const auto value = read<T>(field);
    if (value.has_value()) {
      return value.value();
    } else {
      logDebug() << "The field" << field << "was not specified, using fallback.";
      return defaultValue;
    }
  }

  /**
   * @brief The values that the field lists, separated by spaces; none without the field.
   *
   * The converter of the parameter file makes one text of a list, which YAML does not read as a
   * vector: that takes a sequence.
   */
  template <typename T>
  std::vector<T> readList(const std::string& field) {
    std::istringstream words(readWithDefault<std::string>(field, ""));
    std::vector<T> values;
    for (std::string word; words >> word;) {
      try {
        values.push_back(YAML::Node(word).as<T>());
      } catch (const std::exception& e) {
        logError() << "The field" << field << "lists values separated by spaces, but" << word
                   << "is none:" << e.what();
      }
    }
    return values;
  }

  // TODO(David): long-term (if we don't switch to another format first), merge readWithDefaultEnum
  // with readWithDefaultStringEnum, i.e. allow both numerical and textual values for an enum (can
  // we maybe auto-generate a parser from an enum definition?)
  template <typename T>
  T readWithDefaultEnum(const std::string& field,
                        const T& defaultValue,
                        const std::unordered_set<T>& validValues) {
    const int value = readWithDefault(field, static_cast<int>(defaultValue));
    if (validValues.find(static_cast<T>(value)) == validValues.end()) {
      logError() << "The field" << field << "had an invalid enum value:" << value;
    }
    return static_cast<T>(value);
  }

  /// The value of the enum `T` that the text of `field` names in `validValues` (case-insensitive);
  /// `defaultValue` if it is not given.
  template <typename T>
  T readWithDefaultStringEnum(const std::string& field,
                              const T& defaultValue,
                              const std::unordered_map<std::string, T>& validValues) {
    const auto text = read<std::string>(field);
    if (!text.has_value()) {
      logDebug() << "The field" << field << "was not specified, using fallback.";
      return defaultValue;
    }
    std::string value = text.value();
    sanitize(value);
    if (!validValues.contains(value)) {
      logError() << "The field" << field << "had an invalid enum value:" << value;
    }
    return validValues.at(value);
  }

  /// The value of `field`, converted from its text by `convert`; `defaultValue` if it is not
  /// given.
  template <typename T, typename F>
  T readWithDefaultConverted(const std::string& field, const T& defaultValue, F&& convert) {
    const auto text = read<std::string>(field);
    if (text.has_value()) {
      return std::forward<F>(convert)(text.value());
    }
    logDebug() << "The field" << field << "was not specified, using fallback.";
    return defaultValue;
  }

  // the value of the field if it is required, else `otherwise`
  template <typename T>
  T readIfRequired(const std::string& field, bool required, const T& otherwise = T{}) {
    if (required) {
      const std::string failMessage = "The field " + field + " is required.";
      return readOrFail<T>(field, failMessage);
    } else {
      markUnused({field});
      return otherwise;
    }
  }

  /// The value of the first one of `fields` that is given; the run ends if none is. All but the
  /// first name are deprecated, which a warning tells. Without `required`, nothing gets read, and
  /// the value is T{}.
  template <typename T>
  T readIfRequiredAlternatives(const std::vector<std::string>& fields, bool required) {
    if (required) {
      bool found = false;
      T value = T{};
      for (std::size_t i = 0; i < fields.size(); ++i) {
        if (found) {
          if (i > 0) {
            warnDeprecatedSingle(fields[i]);
          } else {
            markUnused({fields[0]});
          }
        } else {
          const auto tryRead = read<T>(fields[i]);
          if (tryRead.has_value()) {
            found = true;
            value = tryRead.value();
            if (i > 0) {
              logWarning() << "The field name" << fields[i]
                           << "is deprecated; consider changing its name to" << fields[0];
            }
          }
        }
      }
      if (!found) {
        logError() << "The field" << fields[0] << "was not found, but it is required";
      }
      return value;
    } else {
      markUnused(fields);
      return T{};
    }
  }

  template <typename T>
  T readOrFail(const std::string& field, const std::string& failMessage) {
    if (hasField(field)) {
      return readUnsafe<T>(field);
    } else {
      logError() << "The field" << field
                 << "was not found, but it is required (details: " << failMessage.c_str() << ")";
      return T(); // unreachable. TODO(David): use compiler hint instead
    }
  }

  /// The path that `field` gives, if any, from the directory of the parameter file, or else from
  /// the working directory: canonical if the file exists in either, and as it was given if not.
  std::optional<std::string> readPath(const std::string& field);
  std::string readPathOrFail(const std::string& field, const std::string& failMessage);

  void warnDeprecatedSingle(const std::string& field);
  void warnDeprecated(const std::vector<std::string>& fields);
  void warnUnknown(const std::string& prefix = "") const;
  void markUnused(const std::vector<std::string>& fields);
  /// The reader of the section `subnodeName`, always the same one, which this reader owns; without
  /// such a section, one that finds no fields.
  ParameterReader* readSubNode(const std::string& subnodeName);
  bool hasField(const std::string& field);

  /// The names of the fields and sections that the parameter file gives here, in its order.
  [[nodiscard]] std::vector<std::string> fieldNames() const;

  /**
   * @brief Whether reading the parameters looked at the field @p path, given as the names of its
   * sections followed by its own, e.g. {"output", "outputfile"}.
   *
   * A field that was read, marked unused or found deprecated was looked at; one SeisSol does not
   * know of was not.
   */
  [[nodiscard]] bool visited(const std::vector<std::string>& path) const;

  //! @brief A file that a parameter names, as readPath() resolved it.
  struct NamedPath {
    //! the names of the sections of the parameter and its own, e.g. {"equations",
    //! "materialfilename"}
    std::vector<std::string> field;
    std::string path;
  };

  //! @brief The files that the parameters read so far name, here and in the sections below.
  [[nodiscard]] std::vector<NamedPath> paths() const;

  /**
   * @brief The fields of the parameter file that reading the parameters did not look at, as
   * section.field; the ones that warnUnknown() warns of.
   */
  [[nodiscard]] std::vector<std::string> unknownFields() const;

  private:
  template <typename T>
  T readUnsafe(const std::string& field) {
    visited_.emplace(field);
    logDebug() << "The field" << field << "was read.";
    try {
      if constexpr (std::is_same_v<T, bool>) {
        int number = 0;
        return YAML::convert<int>::decode(node_[field], number) ? number > 0
                                                                : node_[field].as<bool>();
      } else {
        return node_[field].as<T>();
      }
    } catch (std::exception& e) {
      logError() << "Error while reading field" << field << ":" << e.what();
      return T(); // unreachable. TODO(David): use compiler hint instead
    }
  }

  // note that yaml-cpp uses shared pointers for the YAML::Node internally. Hence, keep it by-value
  // here (and not as a reference).
  YAML::Node node_;
  std::string rootPath_;
  bool empty_;
  std::unordered_set<std::string> visited_;
  std::unordered_map<std::string, std::shared_ptr<ParameterReader>> subreaders_;
  //! the fields readPath() read here, with what it resolved them to
  std::vector<std::pair<std::string, std::string>> paths_;
};
} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_CORE_DATA_PARAMETERREADER_H_
