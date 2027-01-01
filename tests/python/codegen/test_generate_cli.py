# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause

"""CLI smoke tests for codegen/generate.py

generate.py is invoked from CMake with a large set of build-parameter-dependent
arguments. An argument-schema regression there is expensive because it only
surfaces late in the build pipeline. These tests isolate the CLI surface.

Scope:
 - argparse validation (choices enforcement on --precision)
 - exit-code contract
 - pure helper functions (generate_kernel_name_prefix)

Out of scope:
 - Running full generation — that requires yateto + matrices + a target
   compiler architecture. That belongs in a golden-file test (see plan).
"""

import json
import subprocess
import sys
from pathlib import Path

import pytest

SEISSOL_ROOT = Path(__file__).resolve().parents[3]
GENERATE = SEISSOL_ROOT / "codegen" / "generate.py"


def run_generate(*args):
    """Run generate.py with the given arguments; return CompletedProcess."""
    return subprocess.run(
        [sys.executable, str(GENERATE), *args],
        capture_output=True,
        text=True,
        cwd=str(SEISSOL_ROOT / "codegen"),  # needs relative `kernels.` imports
        timeout=30,
    )


# =============================================================================
# argparse surface
# =============================================================================


class TestGenerateArgparse:

    def test_help_exits_zero(self):
        result = run_generate("--help")
        assert result.returncode == 0, result.stderr

    def test_help_lists_all_documented_flags(self):
        result = run_generate("--help")
        out = result.stdout
        # All flags currently exposed by the argparse schema
        for flag in [
            "--equations",
            "--matricesDir",
            "--basis",
            "--outputDir",
            "--host_arch",
            "--device_backend",
            "--device_arch",
            "--device_vendor",
            "--order",
            "--precision",
            "--numMechanisms",
            "--vectorsize",
            "--memLayout",
            "--multipleSimulations",
            "--PlasticityMethod",
            "--gemm_tools",
            "--device_codegen",
            "--drQuadRule",
            "--executable_libxsmm",
            "--executable_pspamm",
        ]:
            assert flag in out, f"Flag {flag} missing from --help"

    def test_invalid_precision_is_rejected(self):
        result = run_generate("--precision", "float")
        # argparse writes to stderr and exits 2 for invalid choice
        assert result.returncode == 2
        assert "invalid choice" in result.stderr
        assert "'float'" in result.stderr

    @pytest.mark.parametrize("precision", ["s", "d", "f32", "f64"])
    def test_valid_precision_choices_accepted(self, precision):
        # --help still exits 0 with any valid choice
        # This tests that the schema hasn't been narrowed accidentally
        result = run_generate("--precision", precision, "--help")
        assert result.returncode == 0

    def test_non_integer_order_rejected(self):
        result = run_generate("--order", "abc")
        # type=int rejection → argparse exits 2
        assert result.returncode == 2
        assert "invalid int value" in result.stderr

    def test_non_integer_vectorsize_rejected(self):
        result = run_generate("--vectorsize", "quarter")
        assert result.returncode == 2


# =============================================================================
# Running without required args — surfaces the "unprotected None" pattern
# =============================================================================


class TestGenerateWithoutArgs:
    """None of the arguments are actually marked required=True in argparse,
    yet downstream code dereferences them (e.g. cmdLineArgs.vectorsize == 0,
    cmdLineArgs.gemm_tools.replace(" ", "")). Running with no args surfaces
    this: either you get a TypeError/AttributeError, or the script silently
    produces nonsense.

    Documents current behavior without prescribing a fix.
    """

    def test_missing_args_fails_cleanly_or_with_traceback(self):
        # Expected: process crashes, but with a recognizable failure mode
        # NOT: silent success and bogus output
        result = run_generate()
        assert result.returncode != 0


# =============================================================================
# Pure helpers that are importable
# =============================================================================


class TestKernelNamePrefix:
    """generate_kernel_name_prefix is called all over the codegen."""

    def test_gpu_prefix(self):
        # Lazy import — requires yateto; skip if unavailable
        try:
            import sys as _s

            _s.path.insert(0, str(SEISSOL_ROOT / "codegen"))
            from kernels.common import generate_kernel_name_prefix
        except ImportError:
            pytest.skip("yateto submodule not initialized")
        assert generate_kernel_name_prefix("gpu") == "gpu_"

    def test_cpu_no_prefix(self):
        try:
            import sys as _s

            _s.path.insert(0, str(SEISSOL_ROOT / "codegen"))
            from kernels.common import generate_kernel_name_prefix
        except ImportError:
            pytest.skip("yateto submodule not initialized")
        assert generate_kernel_name_prefix("cpu") == ""

    def test_other_targets_return_empty(self):
        """Any non-'gpu' value should return empty — this is the invariant
        callers rely on when they concatenate the prefix."""
        try:
            import sys as _s

            _s.path.insert(0, str(SEISSOL_ROOT / "codegen"))
            from kernels.common import generate_kernel_name_prefix
        except ImportError:
            pytest.skip("yateto submodule not initialized")
        assert generate_kernel_name_prefix("cpu") == ""
        assert generate_kernel_name_prefix("anything_else") == ""
        assert generate_kernel_name_prefix("") == ""


# =============================================================================
# Platform derivation — inline in generate.py, currently untestable without
# refactoring. Documents the logic for future extraction.
# =============================================================================


class TestPlatformDerivation:
    """generate.py contains this logic inline:
        gpu_platforms = ["cuda", "hip", "hipsycl", "acpp", "oneapi"]
        targets = ["gpu", "cpu"] if device_backend in gpu_platforms else ["cpu"]

    If this logic were extracted to a function `derive_targets(device_backend)`,
    it would be trivially testable. Recommended refactor.
    """

    @pytest.mark.parametrize(
        "backend,expected",
        [
            ("cuda", ["gpu", "cpu"]),
            ("hip", ["gpu", "cpu"]),
            ("hipsycl", ["gpu", "cpu"]),
            ("acpp", ["gpu", "cpu"]),
            ("oneapi", ["gpu", "cpu"]),
            ("none", ["cpu"]),
            (None, ["cpu"]),
            ("", ["cpu"]),
            ("fantasy", ["cpu"]),
        ],
    )
    def test_platform_derivation_oracle(self, backend, expected):
        """Oracle for the derive-targets logic.

        If someone extracts this logic, drop the import-the-function call
        in place of the re-implementation here — the test stays valid.
        """
        gpu_platforms = ["cuda", "hip", "hipsycl", "acpp", "oneapi"]
        targets = ["gpu", "cpu"] if backend in gpu_platforms else ["cpu"]
        assert targets == expected


# =============================================================================
# The configurations of one executable
# =============================================================================


def collect_for_a_device(tmp_path, device_codegen, *more, device_backend="cuda"):
    """Run the step of CMake (--mode collect) for a device; `more` overrides arguments."""
    return run_generate(
        "--equations",
        "elastic",
        "--matricesDir",
        str(SEISSOL_ROOT / "codegen" / "matrices"),
        "--outputDir",
        str(tmp_path / "out"),
        "--host_arch",
        "hsw",
        "--order",
        "3",
        "--precision",
        "s",
        "--numMechanisms",
        "0",
        "--memLayout",
        "auto",
        "--multipleSimulations",
        "1",
        "--PlasticityMethod",
        "ip",
        "--gemm_tools",
        "none",
        "--drQuadRule",
        "dunavant",
        "--device_backend",
        device_backend,
        "--device_arch",
        "sm_90",
        "--device_vendor",
        "nvidia",
        "--device_codegen",
        device_codegen,
        "--mode",
        "collect",
        *more,
    )


class TestConfigurationsOfOneExecutable:
    """Configurations that cannot share an executable stop generate.py at once.

    It stops when CMake runs (--mode collect), instead of late in the build.
    """

    CONFIGS = {
        "elastic-o3-f32": ("ConfigElasticO3F32", 3, "s"),
        "elastic-o6-f32": ("ConfigElasticO6F32", 6, "s"),
        "elastic-o3-f64": ("ConfigElasticO3F64", 3, "d"),
    }
    MIXED_PRECISIONS = "chainforge names its kernels without their precision"

    def collect(self, tmp_path, names, device_codegen):
        configs = [
            {
                "key": f"seissol::{self.CONFIGS[name][0]}",
                "name": name,
                "equations": "elastic",
                "solver": "linearck",
                "numMechanisms": 0,
                "order": self.CONFIGS[name][1],
                "precision": self.CONFIGS[name][2],
                "multipleSimulations": 1,
            }
            for name in names
        ]
        path = tmp_path / "configs.json"
        path.write_text(json.dumps(configs), encoding="utf-8")
        return collect_for_a_device(tmp_path, device_codegen, "--configs", str(path))

    def test_chainforge_takes_one_precision_per_executable(self, tmp_path):
        result = self.collect(
            tmp_path, ["elastic-o3-f32", "elastic-o3-f64"], "gemmforge-chainforge"
        )
        assert result.returncode != 0
        assert self.MIXED_PRECISIONS in result.stderr

    def test_chainforge_takes_several_configurations_of_one_precision(self, tmp_path):
        # chainforge itself need not be installed: whatever else stops the run, it is not this
        result = self.collect(
            tmp_path, ["elastic-o3-f32", "elastic-o6-f32"], "gemmforge-chainforge"
        )
        assert self.MIXED_PRECISIONS not in result.stderr

    def test_other_code_generators_take_both_precisions(self, tmp_path):
        result = self.collect(
            tmp_path, ["elastic-o3-f32", "elastic-o3-f64"], "tensorforge"
        )
        assert self.MIXED_PRECISIONS not in result.stderr


# =============================================================================
# The layout rule of the device code generator
# =============================================================================


class TestDeviceLayoutRule:
    """--device_layout_rule (DEVICE_LAYOUT_RULE) without what it needs stops generate.py at once,
    rather than leave the tensors as they are."""

    @pytest.mark.parametrize(
        "device_backend,device_codegen",
        [("none", "tensorforge"), ("cuda", "gemmforge-chainforge")],
    )
    def test_it_is_the_one_of_tensorforge(
        self, tmp_path, device_backend, device_codegen
    ):
        result = collect_for_a_device(
            tmp_path,
            device_codegen,
            "--device_layout_rule",
            device_backend=device_backend,
        )
        assert result.returncode != 0
        assert "it needs a GPU build with TensorForge" in result.stderr

    @pytest.mark.parametrize("override", ["--vectorsize", "--alignment"])
    def test_it_excludes_other_paddings(self, tmp_path, override):
        result = collect_for_a_device(
            tmp_path, "tensorforge", "--device_layout_rule", override, "128"
        )
        assert result.returncode != 0
        assert "cannot be combined with OVERRIDE_VECTORSIZE" in result.stderr
