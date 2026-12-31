// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_READER_SCRIPTING_READERBUILDER_H_
#define SEISSOL_SRC_READER_SCRIPTING_READERBUILDER_H_

#include "Expr/Program.h"
#include "Reader/Scripting/DataReader.h"

#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <vector>

namespace seissol::reader::scripting {

/// Who says when the program of a script is called.
enum class ScriptCalls : std::uint8_t {
  /// its consumer, which evaluates it where and when it needs the values: a script that gives an
  /// interval of its calls (`every`, expr::Program::callInterval()) is a configuration error
  ByConsumer,
  /// the script, by its interval, if it gives one: for a consumer that keeps to it
  ByScript
};

/// The reader of the script `path`, by its prefix or else its extension: `lua:` or a .lua file for
/// a Lua model (compiled where the Lua frontend translates it), `sderiv:` or a .sderiv file for an
/// sderiv module, `python:` or a .py file for a model in Python -- through the core file next to
/// it, which `python -m seissol.trace` writes, checked against it --, `easi:` or any other file
/// for an easi file.
std::unique_ptr<DataReader> buildReader(const std::string& path,
                                        const std::vector<std::string>& defaultInArgs);

/// How a run evaluates its easi files: by the programs the easi walker makes of them, by these once
/// they are compared with easi at their first calls, or by easi.
enum class EasiMode : std::uint8_t { Walker, Check, Easi };

/// The mode SEISSOL_EASI asks for: walker, which is the default, check or easi. A configuration
/// error for anything else, and for check in a build without easi.
[[nodiscard]] EasiMode easiMode();

/// Whether the script `path` is an easi file, as buildReader() tells it.
[[nodiscard]] bool isEasiFile(const std::string& path);

/// The easi file `path`, evaluated by easi: a reader that is called with a new table every time,
/// by one thread at a time. A configuration error in a build without easi.
std::unique_ptr<DataReader> buildEasiReader(const std::string& path,
                                            const std::vector<std::string>& dimensions);

/// The program of the script `path`, if it compiles to one: an sderiv module (`sderiv:` or a
/// .sderiv file), a model in Python (`python:` or a .py file, through its core file), or a Lua
/// model the Lua frontend translates (`lua:` or a .lua file). Nothing for
/// an easi file, or for a Lua model the frontend does not translate, in which case `reason` (if
/// given) says why. An sderiv module that does not compile is a configuration error, and so is one
/// that gives an interval of its calls, unless `calls` is ScriptCalls::ByScript.
std::optional<expr::Program> buildProgram(const std::string& path,
                                          std::string* reason = nullptr,
                                          ScriptCalls calls = ScriptCalls::ByConsumer);

/// Which parameters to ask an easi file for, given those it supplies.
using ParameterChoice =
    std::function<std::vector<std::string>(const std::set<std::string>& supplied)>;

/// As buildProgram(), but also for an easi file: the program of the parameters that `choose` asks
/// for, at points of the dimensions `dimensions`. A script of another kind gives all its outputs,
/// which `choose` is told. Nothing for an easi file the easi walker does not translate or read,
/// with the reason.
std::optional<expr::Program> buildProgram(const std::string& path,
                                          const std::vector<std::string>& dimensions,
                                          const ParameterChoice& choose,
                                          std::string* reason = nullptr,
                                          ScriptCalls calls = ScriptCalls::ByConsumer);

/// The file of the script `path`, without its prefix.
[[nodiscard]] std::string scriptFileOf(const std::string& path);

} // namespace seissol::reader::scripting
#endif // SEISSOL_SRC_READER_SCRIPTING_READERBUILDER_H_
