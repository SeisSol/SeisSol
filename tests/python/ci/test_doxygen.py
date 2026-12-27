# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause

"""Tests for scripts/ci/doxygen.py: which types need a description, and which of Doxygen's remarks
are errors."""

import pathlib
import shutil

import pytest
from conftest import SEISSOL_ROOT, _load, make_repository

doxygen = _load("doxygen")

ROOT = pathlib.Path("/repository")

MEMBERS = "<sectiondef/>"
BASE = "<basecompoundref>Base</basecompoundref>"
TEMPLATE = "<templateparamlist/>"
ENUM = """<sectiondef><memberdef kind="enum" prot="public"><name>{name}</name>
<briefdescription>{brief}</briefdescription><location file="{file}" line="4"/></memberdef></sectiondef>"""


def undescribed(path, name, contents, kind="struct", file="src/A.h", brief=""):
    """what the check says about one compound in Doxygen's XML output"""
    path.mkdir(exist_ok=True)
    (path / "compound.xml").write_text(
        f"""<doxygen><compounddef kind="{kind}">
<compoundname>{name}</compoundname>{contents}<briefdescription>{brief}</briefdescription>
<detaileddescription>
</detaileddescription><location file="{file}" line="3"/></compounddef></doxygen>"""
    )
    return [str(remark) for remark in doxygen.types_without_description(path)]


@pytest.mark.parametrize("contents", [MEMBERS, BASE, TEMPLATE, "<innerclass/>"])
def test_a_type_needs_a_description(tmp_path, contents):
    assert undescribed(tmp_path, "seissol::A", contents) == [
        "src/A.h:3: seissol::A has no description"
    ]
    brief = "<para>What it is <ref>for</ref>.</para>"
    assert undescribed(tmp_path, "seissol::A", contents, brief=brief) == []


@pytest.mark.parametrize(
    "name, contents, file",
    [
        ("seissol::Tag", "", "src/A.h"),
        ("seissol::A&lt; int &gt;", TEMPLATE + MEMBERS, "src/A.h"),
        ("seissol::A&lt; int &gt;::Inner", MEMBERS, "src/A.h"),
        ("seissol::Helper", MEMBERS, "src/A.cpp"),
    ],
)
def test_what_needs_no_description(tmp_path, name, contents, file):
    assert undescribed(tmp_path, name, contents, file=file) == []


def test_an_enumeration_needs_a_description(tmp_path):
    def check(name, brief="", file="src/A.h"):
        enum = ENUM.format(name=name, brief=brief, file=file)
        return undescribed(tmp_path, "seissol", enum, kind="namespace")

    assert check("Kind") == ["src/A.h:4: Kind has no description"]
    assert check("Kind", brief="<para>Which kind.</para>") == []
    assert check("Kind", file="src/A.cpp") == []
    assert check("") == []


def test_a_wrong_comment_comes_once_and_with_all_of_its_lines():
    log = """/repository/src/A.h:3: warning: The following parameters of f(int a) are not documented:
  parameter 'a'
/repository/src/B.h:7: warning: Found unknown command '\\in'
/repository/src/B.h:7: warning: Found unknown command '\\in'
"""
    assert [str(remark) for remark in doxygen.wrong_comments(log, ROOT)] == [
        "src/A.h:3: The following parameters of f(int a) are not documented:\n  parameter 'a'",
        "src/B.h:7: Found unknown command '\\in'",
    ]


def test_a_definition_that_doxygen_does_not_recognize_is_no_error():
    log = """/repository/src/A.cpp:3: warning: no uniquely matching class member found for
  void seissol::A::f(Real< Cfg > *x)
Possible candidates:
  'void seissol::A::f(real *x)' at line 5 of file /repository/src/A.h
"""
    assert doxygen.wrong_comments(log, ROOT) == []


@pytest.mark.skipif(shutil.which("doxygen") is None, reason="needs Doxygen")
def test_with_doxygen(tmp_path, capfd):
    settings = SEISSOL_ROOT / doxygen.SETTINGS
    described = """/// Adds.
struct Adder {
  /// The sum of `a` and `b`.
  /// @param a one number
  /// @param b another one
  static int sum(int a, int b);
  int state;
};
struct Tag {};
"""
    files = {
        doxygen.SETTINGS: settings.read_text(encoding="utf-8"),
        "docs/doxygen/main-page.md": "# The code\n",
        "app/Main.cpp": "int main() {}\n",
        "src/Adder.h": described,
    }
    root = make_repository(tmp_path / "right", files)
    assert doxygen.main(["--root", str(root)]) == 0

    files["src/Adder.h"] = described.replace("@param b", "@param c")
    files["src/Other/Kind.h"] = "namespace a {\nenum class Kind { A, B };\n}\n"
    root = make_repository(tmp_path / "wrong", files)
    capfd.readouterr()
    assert doxygen.main(["--root", str(root)]) == 1
    report = capfd.readouterr().out
    assert "src/Other/Kind.h:2: Kind has no description" in report
    assert "src/Adder.h" in report and "'c'" in report
    assert doxygen.main(["--root", str(root), "src/Other"]) == 1
    assert "src/Adder.h" not in capfd.readouterr().out

    assert doxygen.main(["--root", str(root), "--html", str(tmp_path / "pages")]) == 0
    assert (tmp_path / "pages" / "html" / "index.html").is_file()
