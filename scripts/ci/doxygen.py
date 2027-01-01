#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Checks the comments of the C++ code with Doxygen, or writes the pages made from them (--html DIR).

An error is
  a type without a description      a struct, class, union or enumeration of a header; one or two
                                    sentences on what it is for and what its name does not tell
  a comment that Doxygen cannot     a @param that the function does not have, or for a part of its
  make sense of                     parameters only; a link to nothing; an unknown command or tag

What needs no description: a specialization of a template (the template has one), a tag (a type
without contents and parameters, which is all name), whatever lies in a .cpp file, and functions and
members whose name and type say it all.

The settings are in docs/doxygen/Doxyfile.
"""

import argparse
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
from xml.etree import ElementTree

SETTINGS = "docs/doxygen/Doxyfile"

WARNING = re.compile(
    r"^(?P<file>[^:\n]+):(?P<line>\d+): (?:warning|error): (?P<text>.*)$"
)
# Doxygen compares the types of a declaration and of its definition as text, and gives up where one of
# them uses an alias
IGNORED = (
    "no uniquely matching class member found for",
    "no matching class member found for",
)


class Remark:
    """What Doxygen says about one place of the code; `more` are the lines that follow."""

    def __init__(self, file, line, text):
        self.file = file
        self.line = line
        self.text = text
        self.more = []

    def __str__(self):
        return "\n".join([f"{self.file}:{self.line}: {self.text}"] + self.more)


def parse(log, root):
    """The remarks in the text of Doxygen's log, with the files relative to `root`."""
    remarks = []
    for line in log.splitlines():
        match = WARNING.match(line)
        if match:
            file = pathlib.Path(match["file"])
            if file.is_absolute() and file.is_relative_to(root):
                file = file.relative_to(root)
            remarks.append(
                Remark(file.as_posix(), int(match["line"]), match["text"].strip())
            )
        elif remarks and line.strip():
            remarks[-1].more.append(line.rstrip())
    return remarks


def ordered(remarks):
    """The remarks by file and line, each once (Doxygen repeats some for every derived class)."""
    return sorted(
        {str(r): r for r in remarks}.values(), key=lambda r: (r.file, r.line, r.text)
    )


def wrong_comments(log, root):
    """The comments that Doxygen cannot make sense of."""
    return ordered(r for r in parse(log, root) if not r.text.startswith(IGNORED))


def is_described(element):
    """Whether a type of Doxygen's XML output has a description."""
    return any(
        "".join(part.itertext()).strip()
        for kind in ("briefdescription", "detaileddescription")
        for part in element.findall(kind)
    )


def types_without_description(xml):
    """The types of the headers that lack a description, from Doxygen's XML output in `xml`."""
    found = []

    def add(element, name):
        place = element.find("location")
        if not is_described(element) and place.get("file").endswith(".h"):
            text = f"{name} has no description"
            found.append(Remark(place.get("file"), int(place.get("line")), text))

    for file in pathlib.Path(xml).glob("*.xml"):
        for compound in ElementTree.parse(file).iter("compounddef"):
            scope = compound.findtext("compoundname")
            if "<" in scope:
                continue
            if compound.get("kind") in ("class", "struct", "union"):
                contents = ("sectiondef", "innerclass", "basecompoundref")
                if any(
                    compound.find(kind) is not None
                    for kind in contents + ("templateparamlist",)
                ):
                    add(compound, scope)
            for member in compound.iter("memberdef"):
                if member.get("kind") == "enum" and member.findtext("name"):
                    add(member, member.findtext("name"))
    return ordered(found)


def run(program, root, output, pages):
    """Runs Doxygen on the repository at `root`: for the pages (output/html), or for the XML output
    (output/xml) and the log (output/warnings.txt) that the check needs."""
    log = pathlib.Path(output) / "warnings.txt"
    settings = (pathlib.Path(root) / SETTINGS).read_text(encoding="utf-8")
    settings += f'\nOUTPUT_DIRECTORY = "{output}"\nWARN_LOGFILE = "{log}"\n'
    settings += f"GENERATE_HTML = {'YES' if pages else 'NO'}\n"
    settings += f"GENERATE_XML = {'NO' if pages else 'YES'}\nXML_PROGRAMLISTING = NO\n"
    subprocess.run([program, "-"], input=settings, cwd=root, text=True, check=True)


def main(arguments=None):
    """Prints the types without a description and the comments that Doxygen cannot make
    sense of, and returns 1 if there are any; with `--html`, writes the pages instead.
    Without Doxygen, returns 2."""
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--root",
        type=pathlib.Path,
        default=pathlib.Path(__file__).resolve().parents[2],
        help="the repository",
    )
    parser.add_argument(
        "--html",
        type=pathlib.Path,
        metavar="DIR",
        help="write the pages to DIR/html, check nothing",
    )
    parser.add_argument("--doxygen", default="doxygen", help="the program")
    parser.add_argument(
        "files", nargs="*", help="check these files or directories only"
    )
    args = parser.parse_args(arguments)

    if shutil.which(args.doxygen) is None:
        print(f"{args.doxygen} is not installed.", file=sys.stderr)
        return 2
    root = args.root.resolve()
    if args.html:
        args.html.mkdir(parents=True, exist_ok=True)
        run(args.doxygen, root, args.html.resolve(), True)
        print(f"The pages start at {args.html / 'html' / 'index.html'}.")
        return 0
    with tempfile.TemporaryDirectory() as output:
        run(args.doxygen, root, output, False)
        log = pathlib.Path(output) / "warnings.txt"
        types = types_without_description(pathlib.Path(output) / "xml")
        wrong = wrong_comments(log.read_text(encoding="utf-8", errors="replace"), root)

    if args.files:
        wanted = tuple(pathlib.PurePosixPath(name).as_posix() for name in args.files)
        types, wrong = (
            [
                r
                for r in found
                if (r.file + "/").startswith(tuple(w + "/" for w in wanted))
            ]
            for found in (types, wrong)
        )
    for remark in types + wrong:
        print(remark)
    if types or wrong:
        print(
            f"\n{len(types)} types without a description, "
            f"{len(wrong)} comments that Doxygen cannot make sense of."
        )
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
