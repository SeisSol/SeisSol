# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for scripts/ci/documented.py: what the code reads, and what counts as documented."""

import pytest
from conftest import SEISSOL_ROOT, _load, make_repository

documented = _load("documented")

READER = '#include "Core/Data/ParameterReader.h"\n'


def missing(path, code="", page="", cmake=""):
    """the names that the documentation `page` lacks, for the source file `code`"""
    root = make_repository(
        path,
        {
            "src/Read.cpp": READER + code,
            "docs/page.rst": page,
            "CMakeLists.txt": cmake,
        },
    )
    return [(kind, name) for kind, name, _, _ in documented.undocumented(root)]


@pytest.mark.parametrize(
    "code, name",
    [
        ('reader->readWithDefault("cfl", 0.5);', "cfl"),
        ('reader->read<double>("cfl");', "cfl"),
        (
            'reader->readWithDefaultEnum<Kind>(\n      "cfl", Kind::A, {Kind::A});',
            "cfl",
        ),
        ('if (reader->hasField("cfl")) {}', "cfl"),
        ('readTimeSeriesMode(reader, "cfl", std::nullopt);', "cfl"),
        ('const Names Legacy{.first = "cfl", .second = "cfl"};', "cfl"),
        ('for (const auto* field : {"cfl", "cfl"}) {}', "cfl"),
    ],
)
def test_the_ways_to_read_a_parameter(tmp_path, code, name):
    assert ("parameter", name) in missing(
        tmp_path / "without", code, "The cfl is a number."
    )
    assert missing(tmp_path / "with", code, "``CFL`` is a number.") == []


@pytest.mark.parametrize(
    "page",
    ["``CFL``", ":code:`CFL`", "``CFL = 0.5``", "  CFL = 0.5 ! at most 1", "!CFL=0.5"],
)
def test_what_shows_a_parameter(tmp_path, page):
    assert missing(tmp_path, 'reader->readWithDefault("cfl", 0.5);', page) == []


def test_a_file_without_a_reader_reads_no_parameters(tmp_path):
    root = make_repository(
        tmp_path, {"src/File.cpp": 'reader.readAttribute("__order");'}
    )
    assert documented.undocumented(root) == []


def test_a_name_with_a_number(tmp_path):
    code = 'reader->readPath("filename" + std::to_string(i));'
    assert missing(tmp_path / "a", code, "``FileName``") == [
        ("parameter", "filename<i>")
    ]
    assert missing(tmp_path / "b", code, "``FileName<i>``") == []
    assert missing(tmp_path / "c", code, "``FileName1``") == []


def test_a_name_with_a_word(tmp_path):
    code = 'reader.read<double>("fluxrpart" + suffix); readFluxSetting(reader, "nearfault");'
    assert missing(tmp_path / "a", code, "``numflux``") == [
        ("parameter", "fluxrpart...")
    ]
    assert missing(tmp_path / "b", code, "``FluxRPartNearFault``") == []


def test_a_section(tmp_path):
    code = 'baseReader->readSubNode("equations");'
    assert missing(tmp_path / "a", code, "``equations``") == [("section", "equations")]
    assert missing(tmp_path / "b", code, "the section ``&Equations``") == []


def test_an_environment_variable(tmp_path):
    code = 'env.get<bool>("COMMTHREAD", true); utils::Env("CUDA_").get("QUEUES", 8);'
    assert missing(tmp_path / "a", code, "``seissol_commthread``") == [
        ("environment variable", "COMMTHREAD"),
        ("environment variable", "QUEUES"),
    ]
    assert missing(tmp_path / "b", code, "SEISSOL_COMMTHREAD=0, CUDA_QUEUES") == []


def test_an_option_of_a_program(tmp_path):
    code = 'args.addOption("check-depth", 0, "depth"); args.addEnumOption(\n "mode", modes);'
    assert missing(tmp_path / "a", code, "``--check``, ``-m``, ``---mode``") == [
        ("option", "--check-depth"),
        ("option", "--mode"),
    ]
    page = "``--check-depth=files``\n\n.. option:: -m MODE, --mode=MODE\n"
    assert missing(tmp_path / "b", code, page) == []


def test_a_build_option(tmp_path):
    cmake = (
        'option(LTO "optimize" OFF)\n'
        'set(ORDER 6 CACHE STRING "the order")\n'
        'set(FOUND 1 CACHE INTERNAL "")\n'
        'set(TARGETS "a" CACHE STRING "" FORCE)\n'
    )
    assert missing(tmp_path / "a", cmake=cmake) == [
        ("build option", "LTO"),
        ("build option", "ORDER"),
    ]
    assert missing(tmp_path / "b", page="``LTO``, ``ORDER``", cmake=cmake) == []


def test_the_documentation_of_seissol_is_complete():
    assert documented.undocumented(SEISSOL_ROOT) == []
