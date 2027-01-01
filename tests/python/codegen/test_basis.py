# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Unit tests for the basis of a build and where its matrices lie
(codegen/kernels/basis.py)."""

import json
import lzma
import os
from pathlib import Path

import kernels.basis
import pytest
from kernels.basis import NAMES, Basis, count, directory, shared

MATRICES = str(Path(kernels.basis.__file__).resolve().parent.parent / "matrices")


class TestDirectory:
    def test_dubiner_lies_in_the_matrix_directory(self):
        assert directory("matrices", "dubiner") == "matrices"

    @pytest.mark.parametrize("name", NAMES[1:])
    def test_another_basis_lies_in_a_directory_of_its_name(self, name):
        assert directory("matrices", name) == os.path.join("matrices", name)

    def test_unknown_basis_is_rejected(self):
        with pytest.raises(ValueError):
            directory("matrices", "legendre")


class TestShared:
    def test_shared_files_of_the_dubiner_basis_lie_next_to_its_matrices(self, tmp_path):
        assert shared(str(tmp_path), "vtkbase.json") == str(tmp_path / "vtkbase.json")

    def test_shared_files_of_another_basis_lie_one_directory_up(self, tmp_path):
        own = tmp_path / "bernstein"
        own.mkdir()
        (own / "basis.json").write_text("{}")
        assert shared(str(own), "vtkbase.json") == str(tmp_path / "vtkbase.json")


class TestBasis:
    def test_without_a_description_it_is_the_dubiner_basis(self, tmp_path):
        basis = Basis(str(tmp_path))
        assert basis.name == "dubiner"
        assert basis.hierarchical and basis.orthogonal and not basis.orthonormal
        assert basis.mass == "diagonal"

    def test_reads_the_description(self, tmp_path):
        description = {
            "family": "bernstein",
            "hierarchical": False,
            "orthogonal": False,
            "orthonormal": False,
            "mass": "dense",
        }
        (tmp_path / "basis.json").write_text(json.dumps(description))
        basis = Basis(str(tmp_path))
        assert basis.name == "bernstein"
        assert not basis.hierarchical and not basis.orthogonal
        assert basis.mass == "dense"

    @pytest.mark.parametrize("name", NAMES)
    def test_the_matrices_of_a_basis_state_it(self, name):
        # the directory of every basis there is states the basis it holds
        basis = Basis(directory(MATRICES, name))
        assert basis.name == name
        assert basis.hierarchical == (name != "bernstein")
        assert basis.orthonormal == (name == "dubiner-normalized")


def read(name, filename, tensors):
    """The shapes and the entries of some tensors in a file of a basis, plain or
    compressed."""
    path = Path(directory(MATRICES, name)) / filename
    if path.exists():
        content = path.read_text()
    else:
        content = lzma.open(f"{path}.xz", "rt").read()
    matrices = {matrix["name"]: matrix for matrix in json.loads(content)}
    result = []
    for tensor in tensors:
        matrix = matrices[tensor]
        shape = matrix.get("shape") or [matrix["rows"], matrix["columns"]]
        # some files give the entries of a vector a column as well
        entries = {
            tuple(entry[: len(shape)]): float(entry[-1]) for entry in matrix["entries"]
        }
        result.append((shape, entries))
    return result


@pytest.mark.parametrize("order", range(2, 9))
@pytest.mark.parametrize("pointSet", ["nb", "sq", "ip"])
@pytest.mark.parametrize("name", NAMES[1:])
def test_the_points_do_not_depend_on_the_basis(name, pointSet, order):
    # SeisSol looks the points up in tables of its own, the same for every basis
    # (projection::identifyNodalSet3D)
    filename = f"plasticity-{pointSet}-matrices-{order}.json"
    ((shape, points),) = read(name, filename, ["vNodes"])
    ((expectedShape, expected),) = read(NAMES[0], filename, ["vNodes"])
    assert shape == expectedShape
    assert points == pytest.approx(expected, abs=1e-12)


@pytest.mark.parametrize("order", range(2, 9))
@pytest.mark.parametrize("rule", ["dunavant", "stroud"])
@pytest.mark.parametrize("name", NAMES[1:])
def test_the_rule_on_the_faults_does_not_depend_on_the_basis(name, rule, order):
    filename = f"dr_{rule}_matrices_{order}.json"
    tensors = ["quadpoints", "quadweights"]
    for (shape, entries), (expectedShape, expected) in zip(
        read(name, filename, tensors), read(NAMES[0], filename, tensors)
    ):
        assert shape == expectedShape
        assert entries == pytest.approx(expected, abs=1e-12)


def test_count():
    # the polynomials up to a degree in three variables, and in two
    assert [count(degree) for degree in range(-1, 5)] == [0, 1, 4, 10, 20, 35]
    assert [count(degree, 2) for degree in range(4)] == [1, 3, 6, 10]
