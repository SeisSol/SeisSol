// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "ReaderBuilder.h"

#include "Expr/Program.h"
#include "Expr/Rewrite.h"
#include "Expr/SderivFrontend.h"
#include "Reader/Scripting/CompiledReader.h"
#include "Reader/Scripting/DataReader.h"
#include "Reader/Scripting/EasiReader.h"
#include "Reader/Scripting/EasiWalker.h"
#include "Reader/Scripting/LuaFrontend.h"
#include "Reader/Scripting/LuaSyntax.h"

#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <system_error>
#include <utility>
#include <utils/logger.h>
#include <utils/stringutils.h>
#include <vector>

namespace seissol::reader::scripting {

namespace {

/// Everything after the first colon. Not parts[1]: a path may contain further
/// colons, and splitting on all of them then taking one piece is how
/// "lua:/net:2/model.lua" quietly becomes "/net".
std::string stripPrefix(const std::string& path) {
  const auto colon = path.find(':');
  return colon == std::string::npos ? path : path.substr(colon + 1);
}

std::string readFile(const std::string& path) {
  const std::ifstream file(path);
  if (!file) {
    // an unchecked stream would give an empty script, and a reader that
    // silently returns nothing
    logError() << "Could not open the script" << path << ".";
  }
  std::stringstream code;
  code << file.rdbuf();
  return code.str();
}

/// Warns of the script `path`, `warning` (expr::sizeWarning()), if there is any: once, as a run
/// may read a script more than once.
void warnOf(const std::string& path, const std::string& warning) {
  static std::set<std::string> warned;
  if (!warning.empty() && warned.insert(path + ": " + warning).second) {
    logWarning() << "The script" << path << "is unusually large:" << warning << ".";
  }
}

/// The options of the sderiv module `path`.
expr::SderivOptions optionsOf(const std::string& path) {
  expr::SderivOptions options;
  options.file = path;
  options.warn = [path](const std::string& warning) { warnOf(path, warning); };
  return options;
}

/// Ends the run where `program`, of the script `path`, gives an interval of its calls: what it
/// computes would be that of any point and time its consumer asks for.
void refuseInterval(const std::string& path, const expr::Program& program) {
  if (const auto& interval = program.callInterval(); interval.has_value()) {
    logError() << "The script" << path << "is to be called every" << *interval
               << "(`every`), which only the scripts of the wave field and the free surface output "
                  "can be; this one is evaluated wherever and whenever the run needs its values.";
  }
}

/// A Lua model: translated into a program by the Lua frontend (LuaFrontend.h). There is no
/// interpreter of Lua to compare with or to fall back to, as for an sderiv module: a model the
/// frontend does not translate is a configuration error, which names the line and why.
std::unique_ptr<DataReader> buildLua(const std::string& path) {
  const std::string code = readFile(path);
  const lua::LuaOrigin origin{.file = path, .firstLine = 1, .separator = ':'};
  try {
    auto program = lua::translateLuaModule(code, origin);
    expr::supplyRunInputs(program);
    logInfo() << "The Lua model" << path << "is translated into a program of"
              << expr::operationsOf(program) << "operations (the Lua frontend).";
    warnOf(path, expr::sizeWarning(expr::operationsOf(program)));
    return std::make_unique<CompiledReader>(std::move(program), nullptr);
  } catch (const lua::LuaError& error) {
    const std::string where = error.line() > 0 ? origin.at(error.line()) + ": " : std::string();
    logError() << "The Lua model" << path << "is not translated:" << where + error.message();
  }
  return nullptr;
}

/// A .sderiv module names its own outputs, so nothing is passed in and nothing
/// can drift out of step with the file.
///
/// No reference reader is handed to CompiledReader, and that is not an
/// omission: there is no interpreter for this language, so there is neither an
/// oracle to compare against nor a path to fall back TO. A failure is a
/// configuration error, which is what makes the frontend's parse diagnostics
/// load-bearing rather than a convenience.
std::unique_ptr<DataReader> buildSderiv(const std::string& path) {
  const std::string source = readFile(path);
  auto program = expr::compileSderivModule(source, optionsOf(path));
  refuseInterval(path, program);
  expr::supplyRunInputs(program);
  logInfo() << "Compiled the sderiv module" << path << "with" << program.outputs().size()
            << "outputs and" << expr::operationsOf(program) << "operations.";
  return std::make_unique<CompiledReader>(std::move(program), nullptr);
}

/// The core file of the Python model `path`: the file of its name with the extension .sderiv,
/// next to it, as `python -m seissol.trace` writes it.
std::string generatedOf(const std::string& path) {
  const std::filesystem::path source(path);
  return (source.parent_path() / source.stem()).string() + ".sderiv";
}

/// The program of the Python model `path`: its core file (generatedOf()), which records the model
/// as its source, with its hash, which the loader checks -- so a model edited since does not run
/// with the program of before. A configuration error where there is no core file, or one of
/// another source: compute nodes have no Python to write it. Throws expr::SderivError.
expr::Program compilePython(const std::string& path) {
  const std::string core = generatedOf(path);
  std::error_code error;
  if (!std::filesystem::exists(core, error)) {
    logError() << "The Python model" << path << "has no core file" << core
               << "; write it with: python -m seissol.trace" << path;
  }
  auto program = expr::compileSderivModule(readFile(core), optionsOf(core));
  // the core file names the model as its source, relative to itself
  bool written = false;
  for (const auto& entry : program.meta()) {
    if (entry.key == "source" && !entry.values.empty()) {
      const auto named = std::filesystem::path(core).parent_path() / entry.values.front().text;
      written = written || std::filesystem::equivalent(named, path, error);
    }
  }
  if (!written) {
    logError() << "The core file" << core << "was not written from the Python model" << path
               << "(it records another source, or none); write it with: python -m seissol.trace"
               << path;
  }
  return program;
}

/// The reader of the Python model `path`, through its core file (compilePython()).
std::unique_ptr<DataReader> buildPython(const std::string& path) {
  try {
    auto program = compilePython(path);
    refuseInterval(path, program);
    expr::supplyRunInputs(program);
    logInfo() << "Read the core file of the Python model" << path << "with"
              << program.outputs().size() << "outputs and" << expr::operationsOf(program)
              << "operations.";
    return std::make_unique<CompiledReader>(std::move(program), nullptr);
  } catch (const expr::SderivError& error) {
    logError() << "The core file of the Python model" << path << "does not load:" << error.what();
  }
  return nullptr;
}

std::unique_ptr<DataReader> makeEasiReader(const std::string& path,
                                           const std::vector<std::string>& dimensions) {
  return std::make_unique<EasiReader>(path, dimensions);
}

/// An easi file: translated into a program by the easi walker where it translates the file, else
/// evaluated by easi, with a note that names the component it does not translate -- an error in a
/// build without easi. With EasiMode::Check, the program falls back to easi where they differ.
std::unique_ptr<DataReader> buildEasi(const std::string& path,
                                      const std::vector<std::string>& dimensions) {
  const auto mode = easiMode();
  if (mode == EasiMode::Easi) {
    return makeEasiReader(path, dimensions);
  }
  std::string reason;
  try {
    // the whole model once, so that what the walker does not translate shows now, not at a call
    EasiQuery query;
    query.dimensions = dimensions;
    query.parameters = easiParameters(path, dimensions);
    static_cast<void>(easiProgram(path, query));
    auto reader = std::make_unique<EasiProgramReader>(
        path, dimensions, mode == EasiMode::Check ? &makeEasiReader : nullptr);
    logInfo() << "The easi file" << path << "is translated into a program (the easi walker).";
    return reader;
  } catch (const EasiUnsupported& error) {
    reason = error.what();
    if (EasiReader::Available) {
      logInfo() << "easi evaluates the file" << path << ":" << reason;
    }
  } catch (const EasiModelError& error) {
    reason = error.what();
    if (EasiReader::Available) {
      logWarning() << "The easi walker does not read the file" << path << ":" << reason
                   << "; easi evaluates it.";
    }
  }
  if (!EasiReader::Available) {
    logError() << "The easi walker does not read the file" << path << ":" << reason
               << "; easi may, but this build does not have it (EASI=OFF).";
  }
  return makeEasiReader(path, dimensions);
}

bool endsWith(const std::string& text, const std::string& suffix) {
  return text.size() >= suffix.size() && text.ends_with(suffix);
}

/// The kind of a script path: its prefix, else its extension; easi without either.
std::string kindOf(const std::string& path) {
  const auto parts = utils::StringUtils::split(path, ':');
  if (parts.size() > 1 &&
      (parts[0] == "easi" || parts[0] == "lua" || parts[0] == "sderiv" || parts[0] == "python")) {
    return parts[0];
  }
  if (endsWith(path, ".py")) {
    return "python";
  }
  if (endsWith(path, ".lua")) {
    return "lua";
  }
  if (endsWith(path, ".sderiv")) {
    return "sderiv";
  }
  return "easi";
}

/// The file of a script path, without its prefix.
std::string fileOf(const std::string& path) {
  const auto kind = kindOf(path);
  return path.compare(0, kind.size() + 1, kind + ":") == 0 ? stripPrefix(path) : path;
}

} // namespace

EasiMode easiMode() {
  // NOLINTNEXTLINE(concurrency-mt-unsafe)
  const char* given = std::getenv("SEISSOL_EASI");
  const std::string mode = given == nullptr ? std::string("walker") : std::string(given);
  if (mode == "easi") {
    return EasiMode::Easi;
  }
  if (mode != "walker" && mode != "check") {
    logError() << "SEISSOL_EASI is easi, walker or check, not" << mode;
  }
  if (mode == "check" && !EasiReader::Available) {
    logError() << "SEISSOL_EASI=check compares with easi, which this build does not have"
               << "(EASI=OFF).";
  }
  return mode == "check" ? EasiMode::Check : EasiMode::Walker;
}

bool isEasiFile(const std::string& path) { return kindOf(path) == "easi"; }

std::unique_ptr<DataReader> buildEasiReader(const std::string& path,
                                            const std::vector<std::string>& dimensions) {
  return makeEasiReader(fileOf(path), dimensions);
}

std::optional<expr::Program>
    buildProgram(const std::string& path, std::string* reason, ScriptCalls calls) {
  const auto kind = kindOf(path);
  if (kind == "sderiv") {
    const std::string source = readFile(fileOf(path));
    try {
      auto program = expr::compileSderivModule(source, optionsOf(fileOf(path)));
      if (calls == ScriptCalls::ByConsumer) {
        refuseInterval(path, program);
      }
      expr::supplyRunInputs(program);
      return program;
    } catch (const expr::SderivError& error) {
      // an error of the core format names its line and column itself
      if (error.position() >= 0) {
        logError() << "The sderiv module" << path << "does not compile at byte" << error.position()
                   << ":" << error.what();
      } else {
        logError() << "The sderiv module" << path << "does not compile:" << error.what();
      }
    }
  }
  if (kind == "python") {
    try {
      auto program = compilePython(fileOf(path));
      if (calls == ScriptCalls::ByConsumer) {
        refuseInterval(path, program);
      }
      expr::supplyRunInputs(program);
      return program;
    } catch (const expr::SderivError& error) {
      logError() << "The core file of the Python model" << path << "does not load:" << error.what();
    }
  }
  if (kind == "lua") {
    const std::string file = fileOf(path);
    const lua::LuaOrigin origin{.file = file, .firstLine = 1, .separator = ':'};
    try {
      auto program = lua::translateLuaModule(readFile(file), origin);
      expr::supplyRunInputs(program);
      warnOf(file, expr::sizeWarning(expr::operationsOf(program)));
      return program;
    } catch (const lua::LuaError& error) {
      if (reason != nullptr) {
        *reason =
            (error.line() > 0 ? origin.at(error.line()) + ": " : std::string()) + error.message();
      }
      return std::nullopt;
    }
  }
  if (reason != nullptr) {
    *reason = "an easi file does not compile to a program";
  }
  return std::nullopt;
}

std::optional<expr::Program> buildProgram(const std::string& path,
                                          const std::vector<std::string>& dimensions,
                                          const ParameterChoice& choose,
                                          std::string* reason,
                                          ScriptCalls calls) {
  if (kindOf(path) != "easi") {
    auto program = buildProgram(path, reason, calls);
    if (program.has_value()) {
      std::set<std::string> supplied;
      for (const auto& output : program->outputs()) {
        supplied.insert(output.name);
      }
      static_cast<void>(choose(supplied));
    }
    return program;
  }
  try {
    EasiQuery query;
    query.dimensions = dimensions;
    const auto supplied = easiParameters(fileOf(path), dimensions);
    query.parameters = choose({supplied.begin(), supplied.end()});
    return easiProgram(fileOf(path), query);
  } catch (const std::exception& error) {
    // EasiUnsupported and EasiModelError, and what the YAML of the file does not parse with
    if (reason != nullptr) {
      *reason = error.what();
    }
    return std::nullopt;
  }
}

std::string scriptFileOf(const std::string& path) { return fileOf(path); }

std::unique_ptr<DataReader> buildReader(const std::string& path,
                                        const std::vector<std::string>& defaultInArgs) {

  logInfo() << "Reading script" << path << "with default args" << defaultInArgs;

  // by its prefix, else by its extension, as buildProgram() reads it
  const auto kind = kindOf(path);
  if (kind == "lua") {
    return buildLua(fileOf(path));
  }
  if (kind == "sderiv") {
    return buildSderiv(fileOf(path));
  }
  if (kind == "python") {
    return buildPython(fileOf(path));
  }
  return buildEasi(fileOf(path), defaultInArgs);
}

} // namespace seissol::reader::scripting
