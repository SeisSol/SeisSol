# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause

"""
Tests of tests/verification/run_case.py: what it takes for a report of a sanitizer, and how the
ranks of a run share memory.
"""

import os
import sys
from pathlib import Path

import pytest

SEISSOL_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(SEISSOL_ROOT / "tests" / "verification"))

import run_case  # noqa: E402


def race(*location):
    """A report of the thread sanitizer, with the lines that tell whose memory it is about."""
    return "\n".join(
        [
            "==================",
            "WARNING: ThreadSanitizer: data race (pid=12710)",
            "  Write of size 8 at 0x7f74b011efe8 by main thread:",
            "    #0 forRange<...> /src/Core/HostRuntime.h:307:1 (seissol+0x7916f1) (BuildId: c5)",
            "",
            "  Previous read of size 8 at 0x7f74b011efe8 by thread T4:",
            "    #0 .omp_outlined..13 /src/TaskHaloTransport.cpp:117:19 (seissol+0x5833fa)",
            "    #1 <null> <null> (libomp.so.5+0xa778c) (BuildId: c2)",
            "",
            *location,
            "",
            "  Thread T4 (tid=12720, running) created by main thread at:",
            "    #0 pthread_create <null> (seissol+0xf7cbe) (BuildId: c5)",
            "    #1 <null> <null> (libomp.so.5+0xfd157) (BuildId: c2)",
            "",
            "SUMMARY: ThreadSanitizer: data race /src/Core/HostRuntime.h:307:1 in forRange<...>",
            "==================",
            "",
        ]
    )


RUNTIME = [
    "  Location is heap block of size 1048576 at 0x7f74b003e000 allocated by main thread:",
    "    #0 malloc <null> (seissol+0xf5934) (BuildId: c5)",
    "    #1 <null> <null> (libomp.so.5+0x597d2) (BuildId: c2)",
    "    #2 startReceiveAfter /src/HaloTransport.h:99:65 (seissol+0x583682) (BuildId: c5)",
]
SEISSOL = [
    "  Location is heap block of size 64 at 0x7f74b003e000 allocated by main thread:",
    "    #0 operator new(unsigned long) <null> (seissol+0xf5934) (BuildId: c5)",
    "    #1 Storage::allocate /src/Storage.cpp:12:3 (seissol+0x583682) (BuildId: c5)",
    "    #2 <null> <null> (libomp.so.5+0x597d2) (BuildId: c2)",
]
STACK = ["  Location is stack of main thread."]


def test_a_race_in_the_memory_of_the_openmp_runtime_does_not_count():
    assert run_case.sanitizer_reports(race(*RUNTIME)) == []
    assert (
        run_case.sanitizer_reports(race(*RUNTIME) + "a line\n" + race(*RUNTIME)) == []
    )


def test_other_races_count():
    for location in (SEISSOL, STACK, []):
        reports = run_case.sanitizer_reports(race(*RUNTIME) + race(*location))
        assert len(reports) == 1, location
        assert reports[0].startswith("SUMMARY: ThreadSanitizer: data race")


def test_a_race_counts_if_its_lines_are_mixed_with_those_of_another():
    assert len(run_case.sanitizer_reports(race(*RUNTIME, *SEISSOL))) == 1


def test_reports_of_other_sanitizers_count():
    log = "SUMMARY: AddressSanitizer: heap-buffer-overflow /src/a.cpp:12 in f()\n"
    assert run_case.sanitizer_reports(log + race(*RUNTIME)) == [log.strip()]
    assert run_case.sanitizer_reports("no report\n") == []


def setting_of_run(folder, name, ranks, own=None):
    """What a variable of the environment is in a run, `own` being the settings of the user."""
    environment = {
        key: value
        for key, value in os.environ.items()
        if not key.startswith("OMPI_MCA_")
    }
    returncode, output = run_case.run_ranks(
        [sys.executable, "-c", f"import os; print(os.environ.get('{name}'))"],
        folder / "run.log",
        ranks,
        cwd=folder,
        env=environment | (own or {}),
    )
    assert returncode == 0
    return output.decode().strip()


def test_the_ranks_of_each_run_share_memory_in_a_directory_of_their_own(
    tmp_path, monkeypatch
):
    """Runs at the same time do not meet, whatever Open MPI calls their files."""
    monkeypatch.setattr(run_case, "SHARED_MEMORY", tmp_path)
    name = "OMPI_MCA_btl_sm_backing_directory"
    first, second = (setting_of_run(tmp_path, name, 2) for _ in range(2))
    assert Path(first).parent == Path(second).parent == tmp_path
    assert first != second
    # nothing stays behind
    assert [path.name for path in tmp_path.iterdir()] == ["run.log"]
    # a single rank shares its memory with nobody
    assert setting_of_run(tmp_path, name, 1) == "None"
    # what the environment says counts
    assert setting_of_run(tmp_path, name, 2, {name: "/elsewhere"}) == "/elsewhere"


@pytest.mark.parametrize("shared", [True, False])
def test_ucx_stays_out_of_the_windows_of_several_ranks(tmp_path, monkeypatch, shared):
    """Also where the system has no directory for shared memory."""
    monkeypatch.setattr(
        run_case, "SHARED_MEMORY", tmp_path if shared else tmp_path / "missing"
    )
    name = "OMPI_MCA_osc"
    assert setting_of_run(tmp_path, name, 2) == "^ucx"
    assert setting_of_run(tmp_path, name, 1) == "None"
    assert setting_of_run(tmp_path, name, 2, {name: "sm"}) == "sm"
