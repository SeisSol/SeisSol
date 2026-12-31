# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause

"""cmake/CodegenPython.cmake decides which Python the build runs with: the one CMake found if it
has the packages of the code generation, a virtual environment of the build directory otherwise.

The tests configure a project without languages that includes the file. Its requirement files name
wheels written here, with nothing but the names of the packages in them, so that the virtual
environment is set up without network access; the interpreters come without any packages.
"""

import base64
import hashlib
import importlib.util
import os
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

SEISSOL_ROOT = Path(__file__).resolve().parents[3]
BIN = "Scripts" if os.name == "nt" else "bin"

pytestmark = pytest.mark.skipif(shutil.which("cmake") is None, reason="needs cmake")
# Debian and Ubuntu have it in a package of its own, python3-venv
needs_pip = pytest.mark.skipif(
    importlib.util.find_spec("ensurepip") is None, reason="needs ensurepip"
)

LISTS = f"""
cmake_minimum_required(VERSION 3.20)
project(Mini LANGUAGES NONE)
set(CMAKE_MODULE_PATH "{(SEISSOL_ROOT / 'cmake').as_posix()}")
include(CodegenPython)
find_package(PSpaMM QUIET)
message(STATUS "python=${{Python3_EXECUTABLE}}")
message(STATUS "pspamm=${{PSpaMM_PROGRAM}}")
"""


def wheel(directory, package, module, script=None):
    """A wheel of `package` with an empty `module`, and maybe a program."""
    info = f"{package}-1.0.dist-info"
    files = {
        f"{module}/__init__.py": "def main():\n    pass\n",
        f"{info}/METADATA": f"Metadata-Version: 2.1\nName: {package}\nVersion: 1.0\n",
        f"{info}/WHEEL": "Wheel-Version: 1.0\nRoot-Is-Purelib: true\nTag: py3-none-any\n",
    }
    if script:
        files[f"{info}/entry_points.txt"] = (
            f"[console_scripts]\n{script} = {module}:main\n"
        )
    record = []
    path = directory / f"{package}-1.0-py3-none-any.whl"
    with zipfile.ZipFile(path, "w") as archive:
        for name, content in files.items():
            archive.writestr(name, content)
            digest = base64.urlsafe_b64encode(hashlib.sha256(content.encode()).digest())
            record.append(
                f"{name},sha256={digest.rstrip(b'=').decode()},{len(content)}"
            )
        archive.writestr(
            f"{info}/RECORD", "\n".join([*record, f"{info}/RECORD,,"]) + "\n"
        )
    return path


class Project:
    """The project, its interpreter and its build directory."""

    def __init__(self, path):
        self.source = path / "source"
        self.build = path / "build"
        self.wheels = path / "wheels"
        for directory in (self.source / "codegen", self.source / "tests", self.wheels):
            directory.mkdir(parents=True)
        (self.source / "CMakeLists.txt").write_text(LISTS)
        self.python = self.interpreter(path / "python")
        self.require("codegen/requirements.txt", numpy="numpy", pspamm="pypspamm")
        self.require("codegen/requirements-gpu.txt", tensorforge="tensorforge")
        self.require(
            "codegen/requirements-gemmforge.txt",
            gemmforge="gemmforge",
            chainforge="chainforge",
        )
        self.require("tests/requirements.txt", h5py="h5py")

    @staticmethod
    def interpreter(path, *modules):
        """An interpreter that has the named modules, and no others."""
        subprocess.run(
            [sys.executable, "-m", "venv", "--without-pip", path], check=True
        )
        if modules:
            (packages,) = path.glob(
                "Lib/site-packages" if BIN == "Scripts" else "lib/*/site-packages"
            )
            for module in modules:
                (packages / f"{module}.py").write_text(f"print('{module}')\n")
        return path / BIN / Path(sys.executable).name

    def require(self, file, **packages):
        lines = []
        for package, module in packages.items():
            script = "pspamm-generator" if package == "pspamm" else None
            path = wheel(self.wheels, package, module, script)
            lines.append(f"{package} @ {path.as_uri()}\n")
        (self.source / file).write_text("".join(lines))

    def configure(self, *options, fails=False):
        """The output of CMake, and the Python that the build has got."""
        result = subprocess.run(
            ["cmake", "-S", self.source, "-B", self.build, *options],
            capture_output=True,
            text=True,
            # nothing outside of the interpreters; and the environment they run in is not one of them
            env={
                k: v
                for k, v in os.environ.items()
                if k not in ("PYTHONPATH", "VIRTUAL_ENV")
            },
        )
        # CMake breaks the lines of its messages
        self.output = " ".join((result.stdout + result.stderr).split())
        assert (result.returncode != 0) == fails, result.stdout + result.stderr
        found = dict(
            line[3:].split("=", 1)
            for line in result.stdout.splitlines()
            if line.startswith(("-- python=", "-- pspamm="))
        )
        self.pspamm = found.get("pspamm")
        return found.get("python")

    @property
    def venv(self):
        return self.build / "python-venv"

    @property
    def set_up(self):
        return "Setting up a virtual environment" in self.output

    def modules(self):
        """Which of the packages of the requirement files the virtual environment has."""
        code = "import importlib.util as u, sys; print(*(m for m in sys.argv[1:] if u.find_spec(m)))"
        names = ("numpy", "pypspamm", "tensorforge", "gemmforge", "chainforge", "h5py")
        run = subprocess.run(
            [self.venv / BIN / "python", "-c", code, *names],
            capture_output=True,
            text=True,
            check=True,
        )
        return run.stdout.split()


@pytest.fixture(params=[pytest.param("pip", marks=needs_pip), "uv"])
def tool(request):
    """The option that makes CMake take pip, or uv where it is installed."""
    if request.param == "pip":
        return "-DSEISSOL_UV_PROGRAM=OFF"
    if shutil.which("uv") is None:
        pytest.skip("needs uv")
    return f"-DSEISSOL_UV_PROGRAM={shutil.which('uv')}"


@pytest.fixture
def project(tmp_path):
    return Project(tmp_path)


def same(path, other):
    # (not resolved: the interpreter of a virtual environment is a link to the one it comes from)
    return os.path.normcase(os.path.abspath(path)) == os.path.normcase(
        os.path.abspath(other)
    )


def test_sets_up_what_is_missing_once(project, tool):
    base = f"-DPython3_EXECUTABLE={project.python}"
    python = project.configure(base, tool)
    assert project.set_up
    assert "lacks numpy, PSpaMM" in project.output
    assert same(Path(python).parent, project.venv / BIN)
    assert same(Path(project.pspamm).parent, project.venv / BIN)
    assert project.modules() == ["numpy", "pypspamm"]

    # it is complete
    assert project.configure() == python
    assert not project.set_up

    # another set of packages
    assert project.configure("-DTESTING=ON") == python
    assert project.set_up
    assert project.modules() == ["numpy", "pypspamm", "h5py"]

    # it has been removed
    shutil.rmtree(project.venv)
    assert project.configure() == python
    assert project.set_up

    # back to the interpreter it comes from, which misses what the code generation needs
    project.configure("-DCODEGEN_PYTHON_ENV=system", fails=True)
    assert "The code generation needs numpy" in project.output


@needs_pip
def test_keeps_a_complete_interpreter(project, tmp_path):
    complete = project.interpreter(tmp_path / "complete", "numpy", "pypspamm")
    assert same(project.configure(f"-DPython3_EXECUTABLE={complete}"), complete)
    assert not project.set_up
    # what only the tests need does not call for a virtual environment
    assert same(project.configure("-DTESTING=ON"), complete)
    assert not project.venv.exists()
    # unless it is asked for
    python = project.configure("-DCODEGEN_PYTHON_ENV=venv", "-DSEISSOL_UV_PROGRAM=OFF")
    assert same(Path(python).parent, project.venv / BIN)
    assert project.modules() == ["numpy", "pypspamm", "h5py"]
    # the program of PSpaMM changes with the interpreter
    assert same(Path(project.pspamm).parent, project.venv / BIN)
    project.configure("-DCODEGEN_PYTHON_ENV=auto")
    assert not project.pspamm or not same(
        Path(project.pspamm).parent, project.venv / BIN
    )


@pytest.mark.parametrize(
    ("modules", "options", "missing"),
    [
        ("", "GEMM_TOOLS_LIST=PSpaMM,Eigen", "PSpaMM"),
        ("", "GEMM_TOOLS_LIST=Eigen", None),
        # (its module until version 0.3.0)
        ("pspamm", "", None),
        # one of the code generators for GPUs, or the one that is asked for
        ("pypspamm", "DEVICE_BACKEND=none", None),
        ("pypspamm", "DEVICE_BACKEND=cuda", "TensorForge or gemmforge"),
        ("pypspamm gemmforge", "DEVICE_BACKEND=cuda", None),
        ("pypspamm tensorforge", "DEVICE_BACKEND=cuda", None),
        (
            "pypspamm gemmforge",
            "DEVICE_BACKEND=cuda DEVICE_CODEGEN=tensorforge",
            "TensorForge",
        ),
        (
            "tensorforge",
            "DEVICE_BACKEND=hip DEVICE_CODEGEN=gemmforge-chainforge",
            "PSpaMM, gemmforge",
        ),
        ("pypspamm", "DEVICE_BACKEND=oneapi DEVICE_CODEGEN=tinytc", None),
    ],
)
def test_needs_what_the_options_ask_for(project, tmp_path, modules, options, missing):
    python = project.interpreter(tmp_path / "other", "numpy", *modules.split())
    options = [f"-D{option}" for option in options.split()]
    found = project.configure(
        f"-DPython3_EXECUTABLE={python}", "-DCODEGEN_PYTHON_ENV=system", *options
    )
    assert same(found, python)
    if missing is None:
        assert "lacks" not in project.output
    else:
        assert f"lacks {missing}. The build goes on without" in project.output


@needs_pip
def test_installs_what_the_options_ask_for(project):
    project.configure(
        f"-DPython3_EXECUTABLE={project.python}",
        "-DSEISSOL_UV_PROGRAM=OFF",
        "-DDEVICE_BACKEND=cuda",
        "-DDEVICE_CODEGEN=tensorforge,gemmforge-chainforge",
    )
    assert project.modules() == [
        "numpy",
        "pypspamm",
        "tensorforge",
        "gemmforge",
        "chainforge",
    ]


@needs_pip
def test_goes_on_without_network(project, tmp_path):
    # nothing to install from
    shutil.rmtree(project.wheels)
    numpy = project.interpreter(tmp_path / "numpy", "numpy")
    pip = "-DSEISSOL_UV_PROGRAM=OFF"
    assert same(project.configure(f"-DPython3_EXECUTABLE={numpy}", pip), numpy)
    assert project.set_up
    assert "could not be set up" in project.output
    assert "lacks PSpaMM. The build goes on without" in project.output
    # it is not tried again with every run of CMake, unless it is asked for
    assert same(project.configure(), numpy)
    assert not project.set_up
    assert "lacks PSpaMM. The build goes on without" in project.output
    project.wheels.mkdir()
    project.require("codegen/requirements.txt", numpy="numpy", pspamm="pypspamm")
    python = project.configure("-DCODEGEN_PYTHON_ENV=venv")
    assert same(Path(python).parent, project.venv / BIN)
    assert project.configure("-DCODEGEN_PYTHON_ENV=auto") == python


def test_stops_without_numpy(project):
    shutil.rmtree(project.wheels)
    options = (f"-DPython3_EXECUTABLE={project.python}", "-DSEISSOL_UV_PROGRAM=OFF")
    # every run of CMake tries again, since there is nothing to go on with
    for _ in range(2):
        project.configure(*options, fails=True)
        assert project.set_up
        assert "The code generation needs numpy" in project.output


def test_wrong_value(project):
    project.configure("-DCODEGEN_PYTHON_ENV=conda", fails=True)
    assert "it takes auto, venv, or system" in project.output
