# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for the rule of scripts/ci/layering.py on the external libraries of DEPENDENCIES: a unit
that includes a header of one has to link it (seissol-dep-<name>) in its CMakeLists.txt.
"""

import subprocess

from conftest import _load

layering = _load("layering")


def make_repository(path, files):
    """A git repository at `path` with `files` ({relative path: text}), all of them tracked."""
    for name, text in files.items():
        file = path / name
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_text(text, encoding="utf-8")
    subprocess.run(["git", "init", "-q", str(path)], check=True)
    subprocess.run(["git", "-C", str(path), "add", "."], check=True)
    return str(path)


def library_breaks(root):
    graph = layering.Graph(root)
    return {entry for entry in graph.rule_breaks() if entry[0] == "library-not-linked"}


def test_a_unit_that_links_the_library_may_include_it(tmp_path):
    root = make_repository(
        tmp_path,
        {
            "src/Core/IO/CMakeLists.txt": (
                "add_library(seissol-io OBJECT Reader.cpp)\n"
                "target_link_libraries(seissol-io PUBLIC seissol-dep-easi)\n"
            ),
            "src/Core/IO/Reader.cpp": "#include <easi/YAMLParser.h>\n",
        },
    )
    assert library_breaks(root) == set()


def test_a_unit_that_does_not_link_the_library_breaks_the_rule(tmp_path):
    root = make_repository(
        tmp_path,
        {
            "src/Core/IO/CMakeLists.txt": "add_library(seissol-io OBJECT Reader.cpp)\n",
            "src/Core/IO/Reader.cpp": (
                "#include <easi/YAMLParser.h>\n#include <yaml-cpp/yaml.h>\n"
            ),
        },
    )
    assert library_breaks(root) == {
        ("library-not-linked", "Core/IO/Reader.cpp", "easi/YAMLParser.h"),
        ("library-not-linked", "Core/IO/Reader.cpp", "yaml-cpp/yaml.h"),
    }


def test_a_library_counts_for_its_own_unit_only(tmp_path):
    root = make_repository(
        tmp_path,
        {
            "src/Core/IO/CMakeLists.txt": (
                "add_library(seissol-io OBJECT Writer.cpp)\n"
                "target_link_libraries(seissol-io PUBLIC seissol-dep-hdf5)\n"
            ),
            "src/Core/IO/Writer.cpp": "#include <hdf5.h>\n",
            "src/Features/SourceTerm/CMakeLists.txt": (
                "add_library(seissol-sourceterm OBJECT Setup/Reader.cpp)\n"
            ),
            "src/Features/SourceTerm/Setup/Reader.cpp": '#include "netcdf.h"\n#include <hdf5.h>\n',
        },
    )
    assert library_breaks(root) == {
        ("library-not-linked", "Features/SourceTerm/Setup/Reader.cpp", "netcdf.h"),
        ("library-not-linked", "Features/SourceTerm/Setup/Reader.cpp", "hdf5.h"),
    }


def test_other_external_headers_are_no_dependency(tmp_path):
    root = make_repository(
        tmp_path,
        {
            "src/Core/Common/CMakeLists.txt": "add_library(seissol-common OBJECT Common.cpp)\n",
            "src/Core/Common/Common.cpp": "#include <vector>\n#include <Eigen/Dense>\n",
        },
    )
    assert library_breaks(root) == set()
