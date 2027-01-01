#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Checks that the documentation names every parameter, environment variable and build option.

  parameters              the names that the code reads from the parameter file: the string literals
                          in the calls of a reader (read...("name", ...), hasField("name")) and the
                          tables of names (.fileName = "name") of the files with a ParameterReader
  sections                the ones of the parameter file (readSubNode("name")), as &Name
  environment variables   the names read from a utils::Env (env.get...("NAME")), after any prefix
  options of the          the ones of the command lines (args.addOption("name", ...)), as --name
  programs
  build options           option(NAME ...) and set(NAME ... CACHE ...) in CMakeLists.txt and cmake/

A parameter or option is documented if a page of docs/ or docs/parameters.par shows it as code: in
``...`` or :code:`...`, or in an assignment; the case does not matter. A name that the code completes
with a number ("filename" + std::to_string(i)) is documented as filename<i> or with a number; one
that it completes with a word ("numflux" + suffix) if there is a parameter that starts with it. An
environment variable has to be there in upper case.

What is only read for old parameter files belongs into DEPRECATED, with the name that replaced it.
"""

import argparse
import pathlib
import re
import subprocess
import sys

# parameters that only old parameter files use -> what the documentation names instead
DEPRECATED = {
    "etahack": "etadamp",
    "etastop": "etadampend",
}

# functions whose string is no name: it completes the names that they read
COMPLETING = {"readFluxSetting"}

# modules of CMake that come from other projects
FOREIGN = {"cmake/CodeCoverage.cmake"}

READ = re.compile(
    r"\b(?P<call>read\w*|hasField)\s*(?:<[^()]*?>)?\s*\(\s*(?:\w+\s*,\s*)?"
    r'"(?P<name>[A-Za-z0-9_]+)"(?:\s*\+\s*(?P<more>[\w:]+))?'
)
TABLE = re.compile(r'\.\w+ = "(?P<name>[a-z0-9_]+)"')
LIST = re.compile(r"for \(const auto\*? \w+ : \{(?P<names>[^{}]*)\}\)")
ENVIRONMENT = re.compile(
    r"\b\w*[eE]nv\w*(?:\([^()]*\))?\s*\.\s*get\w*\s*(?:<[^()]*?>)?\s*\(\s*"
    r'"(?P<name>[A-Z0-9_]+)"'
)
ARGUMENT = re.compile(r'\badd(?:Enum)?Option\(\s*"(?P<name>[a-z0-9-]+)"')
OPTION = re.compile(r"^\s*(?:option|cmake_dependent_option)\s*\(\s*(?P<name>\w+)", re.M)
CACHED = re.compile(
    r"^\s*set\s*\(\s*(?P<name>\w+)\s[^()]*?\bCACHE\s+(?P<kind>\w+)[^()]*\)", re.M
)


class Repository:
    """The tracked files of the repository at `root`."""

    def __init__(self, root):
        self.root = pathlib.Path(root)

    def files(self, *patterns):
        """(path, text) of the tracked files that match a pattern of git"""
        out = subprocess.run(
            ["git", "-C", str(self.root), "ls-files", "-z", "--", *patterns],
            check=True,
            capture_output=True,
            text=True,
        ).stdout
        for name in filter(None, out.split("\0")):
            path = self.root / name
            if path.is_file():
                yield name, path.read_text(encoding="utf-8", errors="replace")


def line_of(text, position):
    """The number of the line, from 1, that holds the character at `position` of `text`."""
    return text.count("\n", 0, position) + 1


class Documentation:
    """The names that the documentation shows as code."""

    def __init__(self, repository):
        self.names = set()
        self.numbered = set()
        self.sections = set()
        self.variables = set()
        self.arguments = set()
        for _, page in repository.files("docs/*.rst", "docs/*.par"):
            self.variables |= set(re.findall(r"\b[A-Z][A-Z0-9]*_[A-Z0-9_]+\b", page))
            self.arguments |= set(re.findall(r"(?<![\w-])--([a-z][a-z0-9-]*)", page))
            text = page.lower()
            for quoted in re.finditer(r"``([^`]+)``|:code:`([^`]+)`", text):
                code = quoted.group(1) or quoted.group(2)
                self.names |= set(re.findall(r"[a-z_][a-z0-9_]*", code))
            # assignments, also in comments ("! name = value")
            self.names |= set(re.findall(r"\b([a-z_][a-z0-9_]*)\s*=", text))
            self.numbered |= set(re.findall(r"\b([a-z_][a-z0-9_]*)<i>", text))
            self.sections |= set(re.findall(r"&([a-z]\w*)", text))

    def has_parameter(self, name):
        """Whether the manual names the parameter `name`; upper and lower case do not
        matter."""
        return name.lower() in self.names

    def has_numbered_parameter(self, name):
        """Whether the manual names the parameter `name` with a number after it, as
        ``name<i>`` or with one of the numbers."""
        name = name.lower()
        return name in self.numbered or any(
            re.fullmatch(re.escape(name) + r"\d+\w*", known) for known in self.names
        )

    def has_completed_parameter(self, name):
        """Whether the manual names a parameter that starts with `name`: the code
        completes the name at run time."""
        return any(known.startswith(name.lower()) for known in self.names)

    def has_section(self, name):
        """Whether the manual names the section `name` of the parameter file."""
        return name.lower() in self.sections

    def has_argument(self, name):
        """Whether the manual names the command line argument `name`."""
        return name in self.arguments

    def has_variable(self, name):
        """Whether the manual names an environment variable that ends with `name`: the
        code puts a prefix in front of it."""
        return any(known.endswith("_" + name) for known in self.variables)


def undocumented(root):
    """what the documentation does not name, as (kind, name, file, line)"""
    repository = Repository(root)
    documentation = Documentation(repository)
    missing = []

    def report(kind, name, path, text, position):
        missing.append((kind, name, path, line_of(text, position)))

    for path, text in repository.files("src/*.h", "src/*.cpp", "app/*.h", "app/*.cpp"):
        for match in ENVIRONMENT.finditer(text):
            if not documentation.has_variable(match["name"]):
                report(
                    "environment variable",
                    match["name"],
                    path,
                    text,
                    match.start("name"),
                )
        for match in ARGUMENT.finditer(text):
            if not documentation.has_argument(match["name"]):
                report("option", "--" + match["name"], path, text, match.start("name"))
        if "ParameterReader" not in text:
            continue
        for match in READ.finditer(text):
            name = match["name"]
            if match["call"] == "readSubNode":
                if not documentation.has_section(name):
                    report("section", name, path, text, match.start("name"))
            elif match["call"] in COMPLETING:
                continue
            elif match["more"] == "std::to_string":
                if not documentation.has_numbered_parameter(name):
                    report("parameter", name + "<i>", path, text, match.start("name"))
            elif match["more"]:
                if not documentation.has_completed_parameter(name):
                    report("parameter", name + "...", path, text, match.start("name"))
            elif name not in DEPRECATED and not documentation.has_parameter(name):
                report("parameter", name, path, text, match.start("name"))
        for match in TABLE.finditer(text):
            if not documentation.has_parameter(match["name"]):
                report("parameter", match["name"], path, text, match.start("name"))
        for match in LIST.finditer(text):
            for name in re.findall(r'"([a-z0-9_]+)"', match["names"]):
                if not documentation.has_parameter(name):
                    report("parameter", name, path, text, match.start())

    for path, text in repository.files("CMakeLists.txt", "cmake/*.cmake"):
        if path in FOREIGN:
            continue
        options = list(OPTION.finditer(text))
        # what CMake sets for itself (INTERNAL, or by FORCE) is not for the user
        options += [
            match
            for match in CACHED.finditer(text)
            if match["kind"] != "INTERNAL"
            and not re.search(r"\bFORCE\s*\)", match.group())
        ]
        for match in options:
            if not documentation.has_parameter(match["name"]):
                report("build option", match["name"], path, text, match.start("name"))
    return missing


def main():
    """Prints what the manual does not name, and returns 1 if there is something."""
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--root", default=pathlib.Path(__file__).resolve().parents[2])
    args = parser.parse_args()

    missing = undocumented(args.root)
    for kind, name, path, line in missing:
        print(f"{path}:{line}: the documentation does not name the {kind} {name}")
    if missing:
        print("\nDescribe them in docs/ (parameters in docs/parameters.par as well).")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
