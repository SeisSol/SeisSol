# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
"""Tests for the smoke-test driver in scripts/validate/smoke.py."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[3]
DRIVER = REPO_ROOT / "scripts" / "validate" / "smoke.py"

_spec = importlib.util.spec_from_file_location("seissol_smoke", DRIVER)
assert _spec is not None and _spec.loader is not None
smoke = importlib.util.module_from_spec(_spec)
sys.modules["seissol_smoke"] = smoke
_spec.loader.exec_module(smoke)


VALID_FIELDS = {
    "name": "all",
    "cycle-source": "tsc",
    "mode": "kernel",
    "friction-law": "0",
    "time": 0.0123,
    "cycles": 42.0,
    "gflop-libxsmm": 0.0,
    "gflop-pspamm": 0.0,
    "gflop-libxsmm-pspamm": 0.0,
    "gflop-nz": 1.5,
    "gflop-hw": 2.1,
    "gib": 0.4,
    "gib-kernel": 0.3,
    "gflopcycle-nz": 1.0,
    "gflopcycle-hw": 1.4,
    "gibcycle": 0.1,
    "gibcycle-kernel": 0.08,
    "gflops-nz": 122.0,
    "gflops-hw": 170.0,
    "gibs": 32.0,
    "gibs-kernel": 24.0,
    "energy-basis": "none",
    "joules": 0.0,
    "watts": 0.0,
    "gflopj-nz": 0.0,
    "gflopj-hw": 0.0,
    "energy-parts": {},
}


def test_field_table_matches_the_reference_document():
    """The table and a known-good document have to agree, or every run fails."""
    assert set(smoke.PROXY_FIELDS) == set(VALID_FIELDS)


def test_valid_document_passes():
    smoke.check_proxy_fields(dict(VALID_FIELDS), "all")


@pytest.mark.parametrize("field", ["gflopcycle-nz", "gibcycle", "time"])
def test_non_finite_value_is_rejected(field):
    document = dict(VALID_FIELDS)
    document[field] = float("inf")
    with pytest.raises(smoke.CheckFailed, match="not finite"):
        smoke.check_proxy_fields(document, "all")


def test_measured_energy_passes():
    document = dict(VALID_FIELDS)
    document.update(
        {
            "energy-basis": "node",
            "joules": 120.0,
            "watts": 400.0,
            "gflopj-nz": 0.0125,
            "gflopj-hw": 0.0175,
            "energy-parts": {"node": 120.0, "cpu": 30.0},
        }
    )
    smoke.check_proxy_fields(document, "all")


def measured_sum(**changes):
    """A document of a node that counts its CPUs and its GPUs, not itself."""
    document = dict(VALID_FIELDS)
    document.update(
        {
            "energy-basis": "cpu+devices",
            "joules": 120.0,
            "watts": 400.0,
            "gflopj-nz": 0.0125,
            "gflopj-hw": 0.0175,
            "energy-parts": {"cpu": 40.0, "devices": 80.0},
        }
    )
    document.update(changes)
    return document


def test_sum_of_parts_passes():
    smoke.check_proxy_fields(measured_sum(), "all")


@pytest.mark.parametrize("basis", ["rack", "devices+cpu", "devices+accelerators"])
def test_unknown_energy_basis_is_rejected(basis):
    # an unknown part, the parts out of order, the GPUs counted twice
    document = dict(VALID_FIELDS)
    document["energy-basis"] = basis
    with pytest.raises(smoke.CheckFailed, match="energy-basis"):
        smoke.check_proxy_fields(document, "all")


def test_energy_other_than_its_parts_is_rejected():
    with pytest.raises(smoke.CheckFailed, match="is not the energy-parts"):
        smoke.check_proxy_fields(measured_sum(joules=100.0), "all")
    with pytest.raises(smoke.CheckFailed, match="lacks cpu"):
        smoke.check_proxy_fields(
            measured_sum(**{"energy-parts": {"devices": 80.0}}), "all"
        )


def test_unknown_or_negative_part_is_rejected():
    for parts in ({"rack": 1.0}, {"cpu": -1.0, "devices": 80.0}, [40.0]):
        with pytest.raises(smoke.CheckFailed, match="energy-parts: expected"):
            smoke.check_proxy_fields(measured_sum(**{"energy-parts": parts}), "all")


def test_energy_without_a_basis_is_rejected():
    document = dict(VALID_FIELDS)
    document["joules"] = 5.0
    with pytest.raises(smoke.CheckFailed, match="energy-basis is 'none'"):
        smoke.check_proxy_fields(document, "all")


def test_zero_time_is_rejected():
    document = dict(VALID_FIELDS)
    document["time"] = 0.0
    with pytest.raises(smoke.CheckFailed, match="positive"):
        smoke.check_proxy_fields(document, "all")


def test_negative_counter_is_rejected():
    document = dict(VALID_FIELDS)
    document["gib"] = -1.0
    with pytest.raises(smoke.CheckFailed, match="non-negative"):
        smoke.check_proxy_fields(document, "all")


def test_missing_field_is_reported_by_name():
    document = dict(VALID_FIELDS)
    del document["cycles"]
    with pytest.raises(smoke.CheckFailed, match="missing field"):
        smoke.check_proxy_fields(document, "all")


def test_unexpected_field_is_reported_by_name():
    document = dict(VALID_FIELDS)
    document["gflop-newthing"] = 1.0
    with pytest.raises(smoke.CheckFailed, match="unexpected field"):
        smoke.check_proxy_fields(document, "all")


def test_kernel_name_has_to_match_what_was_requested():
    with pytest.raises(smoke.CheckFailed, match="name"):
        smoke.check_proxy_fields(dict(VALID_FIELDS), "ader")


def test_mode_has_to_match_what_was_requested():
    with pytest.raises(smoke.CheckFailed, match="mode"):
        smoke.check_proxy_fields(dict(VALID_FIELDS), "all", "cluster")


def test_cluster_mode_passes_when_requested():
    document = dict(VALID_FIELDS)
    document["mode"] = "cluster"
    smoke.check_proxy_fields(document, "all", "cluster")


def test_engine_mode_passes_when_requested():
    document = dict(VALID_FIELDS)
    document["mode"] = "engine"
    smoke.check_proxy_fields(document, "all", "engine")


def test_the_mode_of_the_proxy_is_the_one_its_options_give():
    assert smoke.proxy_mode_of([]) == "kernel"
    assert smoke.proxy_mode_of(["--plasticity=yield"]) == "kernel"
    assert smoke.proxy_mode_of(["--mode=cluster", "--plasticity=yield"]) == "cluster"
    assert smoke.proxy_mode_of(["--mode=engine"]) == "engine"


def test_hardware_flops_below_nonzero_flops_is_rejected():
    document = dict(VALID_FIELDS)
    document["gflop-nz"] = 9.9
    with pytest.raises(smoke.CheckFailed, match="gflop-hw"):
        smoke.check_proxy_fields(document, "all")


def test_bare_inf_is_diagnosed_as_a_writer_problem():
    text = '{"name":"all","gflopcycle-nz":inf}'
    with pytest.raises(smoke.CheckFailed, match="non-finite number reached the writer"):
        smoke.parse_proxy_json(text)


def test_json_infinity_literal_is_also_rejected():
    text = '{"name":"all","gflopcycle-nz":Infinity}'
    with pytest.raises(smoke.CheckFailed, match="not valid JSON"):
        smoke.parse_proxy_json(text)


def test_preamble_on_stdout_is_reported():
    stdout = 'Cycles via __rdtsc()\n{"name":"all"}\n'
    with pytest.raises(smoke.CheckFailed, match="non-JSON lines"):
        smoke.extract_json_object(stdout)


def test_plain_output_is_not_mistaken_for_json():
    with pytest.raises(smoke.CheckFailed, match="not a JSON object"):
        smoke.extract_json_object("=== PERFORMANCE SUMMARY ===\ntime : 1\n")


def test_signal_death_counts_as_failure():
    smoke.check_termination(-6, expect_failure=True)
    with pytest.raises(smoke.CheckFailed, match="SIGABRT"):
        smoke.check_termination(-6, expect_failure=False)


def test_clean_nonzero_exit_counts_as_failure():
    smoke.check_termination(255, expect_failure=True)
    with pytest.raises(smoke.CheckFailed, match="exit code 255"):
        smoke.check_termination(255, expect_failure=False)


def test_unexpected_success_is_rejected():
    with pytest.raises(smoke.CheckFailed, match="expected an unsuccessful exit"):
        smoke.check_termination(0, expect_failure=True)


@pytest.mark.parametrize(
    "summary",
    [
        "SUMMARY: AddressSanitizer: heap-buffer-overflow /src/a.cpp:12 in f()",
        "SUMMARY: AddressSanitizer: 64 byte(s) leaked in 1 allocation(s).",
        "SUMMARY: LeakSanitizer: 64 byte(s) leaked in 1 allocation(s).",
        "SUMMARY: UndefinedBehaviorSanitizer: undefined-behavior /src/a.cpp:3:7",
        "SUMMARY: ThreadSanitizer: data race /src/a.cpp:40 in g()",
        "SUMMARY: MemorySanitizer: use-of-uninitialized-value /src/a.cpp:9",
    ],
)
def test_sanitizer_report_fails_the_run(summary):
    output = f"Error while reading the parameter file\n==1==ERROR: ...\n{summary}\n"
    with pytest.raises(smoke.CheckFailed, match="1 sanitizer report"):
        smoke.check_no_sanitizer_report(output)


def test_output_without_sanitizer_report_passes():
    smoke.check_no_sanitizer_report(
        "SUMMARY of the run: 3 steps\nAddressSanitizer is not mentioned as a report\n"
    )


def test_expected_failure_with_sanitizer_report_is_rejected(tmp_path):
    """A refusal that a sanitizer report precedes is no clean refusal."""
    script = tmp_path / "refuse.py"
    script.write_text(
        "import sys\n"
        "sys.stderr.write('SUMMARY: AddressSanitizer: heap-use-after-free x.cpp:1\\n')\n"
        "sys.exit(1)\n"
    )
    args = smoke.parse_args(
        ["run", "--expect-failure", "--", sys.executable, str(script)]
    )
    with pytest.raises(smoke.CheckFailed, match="sanitizer report"):
        smoke.mode_run(args)


def test_unknown_cycle_source_is_rejected():
    document = dict(VALID_FIELDS)
    document["cycle-source"] = "rdpmc"
    with pytest.raises(smoke.CheckFailed, match="cycle-source"):
        smoke.check_proxy_fields(document, "all")


def test_absent_counter_may_not_report_ticks():
    document = dict(VALID_FIELDS)
    document["cycle-source"] = "none"
    document["cycles"] = 17.0
    with pytest.raises(smoke.CheckFailed, match="cycles is non-zero"):
        smoke.check_proxy_fields(document, "all")


def test_absent_counter_with_zero_ticks_is_fine():
    document = dict(VALID_FIELDS)
    document["cycle-source"] = "none"
    document["cycles"] = 0.0
    document["gflopcycle-nz"] = 0.0
    document["gflopcycle-hw"] = 0.0
    document["gibcycle"] = 0.0
    document["gibcycle-kernel"] = 0.0
    smoke.check_proxy_fields(document, "all")


def test_combined_gflop_has_to_be_the_sum():
    document = dict(VALID_FIELDS)
    document["gflop-libxsmm"] = 1.0
    document["gflop-pspamm"] = 2.0
    document["gflop-libxsmm-pspamm"] = 5.0
    with pytest.raises(smoke.CheckFailed, match="is not the sum of"):
        smoke.check_proxy_fields(document, "all")
