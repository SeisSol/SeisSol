# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause

"""Tests of what tests/verification/run_case.py takes for a report of a sanitizer."""

import sys
from pathlib import Path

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
