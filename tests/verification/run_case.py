#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Run one verification case and judge the result.

A case is a base parameter file plus a few overrides, run on a generated mini
mesh in its own working directory. This wrapper exists because three things
cannot be expressed in ``add_test`` alone:

* a configuration of the executable may not be one the case can run in (a
  rupture in an acoustic one, say). The case is still registered for it so
  that it stays visible, and is reported as skipped rather than as a failure
  or as nothing at all.
* the parameter file has no include or override mechanism, so the overrides
  have to be applied to a copy of it here.
* a run that finishes with return code zero has not necessarily computed
  anything. The checks below insist that the output is finite and that the
  case actually did what it claims to test.

Every run leaves a small JSON record behind, which the coverage command turns
into the answer to "was every declared case executed by some build".
"""

import argparse
import csv
import hashlib
import importlib.util
import itertools
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

# The comparisons compute with numpy in one thread each. CTest runs them side by side, with each
# other and with the cases, and a BLAS that threads its products starts a thread per CPU in every
# one of them: with the OpenBLAS that the wheels of numpy bring along, as the job of aarch64
# installs them, four comparisons of fault1d-rs-fvw-tp side by side on four CPUs took 350 to
# 430 s each instead of 2 s, its exact solution taking two products of vectors as long as its
# history at every stage of every step. A BLAS reads these variables when numpy loads it, which
# none of the imports above does: OpenBLAS, MKL, OpenBLAS built with OpenMP, and Accelerate, which
# the wheels for macOS take; a run of SeisSol takes its OMP_NUM_THREADS from --threads.
for _variable in (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_variable] = "1"

# the return code CTest is told to read as "skipped"
SKIP_RETURN_CODE = 77

# where Open MPI has the files through which the ranks of a node share memory, on Linux
SHARED_MEMORY = Path("/dev/shm")

SECTION = re.compile(r"^\s*&(\w+)")
ASSIGNMENT = re.compile(r"^(\s*)([A-Za-z_]\w*)(\s*=\s*)(.*)$")
COMPARISON = re.compile(r"^([\w.-]+)\s*(>=|<=|!=|=)\s*(.*)$")
# the line a sanitizer (cmake/sanitizers.cmake) ends each of its reports with; a run that wrote
# one fails, also a refusal that was expected, and also where the sanitizer went on after it
SANITIZER_REPORT = re.compile(
    r"SUMMARY: (?:Address|Leak|Thread|Memory|UndefinedBehavior)Sanitizer\b.*"
)
# a race that the thread sanitizer reports, and where the memory of the race comes from; an
# allocation of the OpenMP runtime of LLVM has the runtime right below the one that allocates
DATA_RACE = re.compile(
    r"^WARNING: ThreadSanitizer: data race.*?^(SUMMARY: ThreadSanitizer: .*?)$",
    re.MULTILINE | re.DOTALL,
)
RACE_LOCATION = re.compile(r"^ +Location is .*(?:\n +#\d+ .*)*", re.MULTILINE)
RUNTIME_MEMORY = re.compile(
    r" +Location is heap block .*\n +#0 \S*alloc .*\n +#1 .*\(libomp\.so[^)]*\)"
)
# what a run that went on after a report of the thread sanitizer ends with
THREAD_SANITIZER_EXIT_CODE = 66


def sanitizer_reports(log):
    """The summaries of the reports of the sanitizers in a log that a run fails with.

    Races in the memory of the OpenMP runtime itself are none: the runtime keeps the data of its
    tasks there, with their copies of the variables, and a new task gets the memory of one that has
    ended. The sanitizer does not see how the runtime synchronizes there, and now and then takes the
    end of the one and the start of the other for a race.
    """
    reports = SANITIZER_REPORT.findall(log)
    for race in DATA_RACE.finditer(log):
        # (more than one location: the lines of the reports of several ranks are mixed)
        locations = RACE_LOCATION.findall(race[0])
        if len(locations) == 1 and RUNTIME_MEMORY.match(locations[0]):
            reports.remove(race[1])
    return reports


# --------------------------------------------------------------------------
# parameter files
# --------------------------------------------------------------------------


class ParameterFile:
    """A minimal editor for the ``&section key = value /`` parameter format.

    Comments and untouched lines are preserved verbatim, because the base file
    is meant to stay readable and reviewable. This is a stopgap: an override
    mechanism in SeisSol itself would remove the need to rewrite the file at
    all, and would also let a test state its configuration in one place
    instead of in a file plus a command line.
    """

    def __init__(self, text):
        # an ordered list of items, each either a raw line outside any section
        # or a [name, lines] section, so that rendering reproduces the input
        self.items = []
        current = None
        for line in text.splitlines():
            match = SECTION.match(line)
            if match is not None:
                current = [match.group(1), []]
                self.items.append(current)
            elif current is not None and line.strip() == "/":
                current = None
            elif current is not None:
                current[1].append(line)
            else:
                self.items.append(line)

    @property
    def sections(self):
        """The sections as pairs of a name and its lines; other text between them is
        left out."""
        return [item for item in self.items if not isinstance(item, str)]

    def set(self, section, key, value):
        """Sets a parameter: in its line if there is one, which keeps its comment, else
        in a new line, or in a new section."""
        for name, lines in self.sections:
            if name.lower() != section.lower():
                continue
            for index, line in enumerate(lines):
                match = ASSIGNMENT.match(line)
                if match is not None and match.group(2).lower() == key.lower():
                    # keep the comment, it usually documents the units
                    comment = ""
                    position = match.group(4).find("!")
                    if position >= 0:
                        comment = " " + match.group(4)[position:]
                    lines[index] = (
                        match.group(1)
                        + match.group(2)
                        + match.group(3)
                        + value
                        + comment
                    )
                    return
            lines.append(f"{key} = {value}")
            return
        self.items.append([section, [f"{key} = {value}"]])

    def get(self, section, key):
        """The value of a parameter as text, without quotes and comments; None if the
        file does not give it."""
        for name, lines in self.sections:
            if name.lower() != section.lower():
                continue
            for line in lines:
                match = ASSIGNMENT.match(line)
                if match is not None and match.group(2).lower() == key.lower():
                    value = match.group(4)
                    position = value.find("!")
                    if position >= 0:
                        value = value[:position]
                    return value.strip().strip("'\"")
        return None

    def values(self, section):
        """All assignments of a section, with the names in lower case."""
        found = {}
        for name, lines in self.sections:
            if name.lower() != section.lower():
                continue
            for line in lines:
                match = ASSIGNMENT.match(line)
                if match is None:
                    continue
                value = match.group(4)
                position = value.find("!")
                if position >= 0:
                    value = value[:position]
                found[match.group(2).lower()] = value.strip().strip("'\"")
        return found

    def render(self):
        """The text of the parameter file."""
        parts = []
        for item in self.items:
            if isinstance(item, str):
                parts.append(item)
            else:
                parts.append(f"&{item[0]}")
                parts.extend(item[1])
                parts.append("/")
        return "\n".join(parts) + "\n"


def simulation_count(parameters, capabilities):
    """The simulations a run computes: SimCount if the parameters set it, else the fused ones."""
    value = parameters.get("equations", "SimCount")
    return int(value) if value is not None else capabilities["fused"]


def apply_overrides(parameters, overrides):
    """Sets the parameters of the overrides, each as `Section.Key=Value`."""
    for override in overrides:
        target, _, value = override.partition("=")
        if not value:
            raise SystemExit(
                f"malformed override {override!r}, expected Section.Key=Value"
            )
        section, _, key = target.rpartition(".")
        if not section:
            raise SystemExit(f"override {override!r} does not name a section")
        parameters.set(section, key, value)


# --------------------------------------------------------------------------
# turned meshes
# --------------------------------------------------------------------------

# a stress tensor of a fault map: the initial stress and the nucleations
_FAULT_STRESS = re.compile(r"^(s|nuc\d*)_(xx|yy|zz|xy|yz|xz)$")


def turned_stresses(values, rotation):
    """The values of a fault map with its stress tensors turned by the
    matrix `rotation`, R sigma R^T. A traction in fault coordinates (T_n,
    Tnuc_s, ...) stays as it is: it turns with the fault."""
    import numpy as np

    turned = dict(values)
    prefixes = {match.group(1) for match in map(_FAULT_STRESS.match, values) if match}
    for prefix in sorted(prefixes):
        tensor = np.zeros((3, 3))
        for i, j, name in (
            (0, 0, "xx"), (1, 1, "yy"), (2, 2, "zz"),
            (0, 1, "xy"), (1, 2, "yz"), (0, 2, "xz"),
        ):  # fmt: skip
            tensor[i, j] = tensor[j, i] = float(values.get(f"{prefix}_{name}", 0.0))
        tensor = rotation @ tensor @ rotation.T
        for i, j, name in (
            (0, 0, "xx"), (1, 1, "yy"), (2, 2, "zz"),
            (0, 1, "xy"), (1, 2, "yz"), (0, 2, "xz"),
        ):  # fmt: skip
            turned[f"{prefix}_{name}"] = float(tensor[i, j])
    return turned


def turned_point(values, rotation):
    """The reference point (XRef, YRef, ZRef) of the DynamicRupture section
    `values`, whose names are in lower case, turned by `rotation`; with
    refPointMethod=1, it is a direction, which turns all the same."""
    import numpy as np

    point = np.array(
        [float(values.get(name, 0.0)) for name in ("xref", "yref", "zref")]
    )
    return rotation @ point


def generate_mesh(parameters, spec):
    """Has SeisSol mesh the box of the mesh spec `spec` (see minimesh.py) itself, with its cube
    generator, in place of reading the mesh: the same cubes, of the same extent and around the same
    center, with the same boundary conditions; a periodic axis has the tag 6 at both ends. Only a
    plain box can be generated: no faults, no split groups, no skew, no rotation, no planes of
    their own, and the vertices numbered along the lattice."""
    plain = {
        "faults": (),
        "group_splits": (),
        "group_base": 1,
        "skew": 0.0,
        "relabel": 0,
        "rotation": (),
        "planes": (),
    }
    for key, value in plain.items():
        given = spec.get(key, value)
        # (JSON gives lists for the tuples)
        if isinstance(value, tuple):
            given = tuple(given)
        if given != value:
            raise SystemExit(
                f"the cube generator makes no mesh with {key} = {given!r}; "
                "it meshes plain boxes only"
            )
    origin = spec.get("origin") or [-0.5 * length for length in spec["size"]]
    tags = {}
    for key, tag in spec.get("boundary", (("all", 1),)):
        if key == "all":
            tags.update(
                {f"{axis}{end}": tag for axis in "xyz" for end in ("min", "max")}
            )
        else:
            tags[key] = tag
    parameters.set("MeshNml", "meshgenerator", "'cubegenerator'")
    parameters.set("MeshNml", "MeshFile", "''")
    for index, axis in enumerate("xyz"):
        periodic = spec["periodic"][index]
        parameters.set("CubeGenerator", f"cube{axis}", str(spec["cells"][index]))
        parameters.set(
            "CubeGenerator", f"cubes{axis}", repr(float(spec["size"][index]))
        )
        parameters.set(
            "CubeGenerator",
            f"cubet{axis}",
            repr(float(origin[index]) + 0.5 * float(spec["size"][index])),
        )
        for end in ("min", "max"):
            tag = 6 if periodic else tags[f"{axis}{end}"]
            parameters.set("CubeGenerator", f"cube{end}{axis}", str(tag))


def turn_case(work, parameters, rotation):
    """Turn a case with the mesh it runs on, which minimesh.py turned by the
    matrix `rotation` (see TURNED there): the receivers, the reference point
    of the fault and the stresses of the fault map are all given for the mesh
    before the turn. The material has to be isotropic and at rest; anything
    else that would have to turn as well is refused, rather than left as it
    is."""
    import fault1d
    import numpy as np

    rotation = np.asarray(rotation, dtype=float)
    initial = (parameters.get("IniCondition", "cICType") or "'Zero'").strip("'\"")
    if initial.lower() != "zero":
        raise SystemExit(f"a turned mesh takes a case at rest, not {initial}")
    material = parameters.get("equations", "MaterialFileName")
    if material:
        path = work / material.strip("'\"")
        if re.search(r"^\s*c\d\d\s*:", path.read_text(encoding="utf-8"), re.M):
            # the stiffness of an isotropic medium is the same in every direction
            maps = fault1d.read_constant_maps(path)
            if not all(
                fault1d.medium_of(maps, group, equations="anisotropic").is_isotropic()
                for group in set(maps) - ({None} if len(maps) > 1 else set())
            ):
                raise SystemExit("a turned mesh takes an isotropic material")

    for section, key in (("Output", "RFileName"), ("Pickpoint", "PPFileName")):
        name = parameters.get(section, key)
        if not name:
            continue
        path = work / name.strip("'\"")
        lines = []
        for line in path.read_text(encoding="utf-8").splitlines():
            if line.strip():
                point = rotation @ np.array([float(value) for value in line.split()])
                lines.append(" ".join(repr(float(value)) for value in point))
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    rupture = parameters.values("DynamicRupture")
    if not rupture:
        return
    for name, value in zip(("XRef", "YRef", "ZRef"), turned_point(rupture, rotation)):
        parameters.set("DynamicRupture", name, repr(float(value)))
    model = rupture.get("modelfilename")
    if model:
        path = work / model.strip("'\"")
        maps = fault1d.read_constant_maps(path)
        if set(maps) != {None}:
            raise SystemExit(f"{path.name} is not a single constant map, to turn")
        turned = turned_stresses(maps[None], rotation)
        lines = [
            f"# {path.name}, turned with the mesh by the runner",
            "!ConstantMap",
            "map:",
        ]
        lines += [f"  {name}: {value!r}" for name, value in turned.items()]
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")


# --------------------------------------------------------------------------
# capabilities
# --------------------------------------------------------------------------


def unmet_requirements(capabilities, requirements):
    """Return the requirements this build does not satisfy.

    A requirement is ``key=a|b``, ``key!=a``, ``key>=n`` or ``key<=n``. A
    capability that is a list, as ``configurations``, meets ``key=a|b`` if it
    holds one of the alternatives, and ``key!=a`` if it holds none of them. An
    unknown key is a failure of the test declaration, not of the build, so it
    raises instead of quietly skipping: a typo that skips everything would
    leave the suite green and empty.
    """
    unmet = []
    for requirement in requirements:
        match = COMPARISON.match(requirement)
        if match is None:
            raise SystemExit(f"malformed requirement {requirement!r}")
        key, operator, wanted = match.groups()
        if key not in capabilities:
            raise SystemExit(
                f"requirement {requirement!r} names an unknown capability; "
                f"known: {', '.join(sorted(capabilities))}"
            )
        have = capabilities[key]
        if operator in ("=", "!="):
            alternatives = [item.strip().lower() for item in wanted.split("|")]
            if isinstance(have, list):
                matched = any(str(item).lower() in alternatives for item in have)
            else:
                matched = str(have).lower() in alternatives
            if matched != (operator == "="):
                shown = ", ".join(map(str, have)) if isinstance(have, list) else have
                unmet.append(f"{key} is {shown}, required {operator} {wanted}")
        else:
            try:
                left, right = float(have), float(wanted)
            except ValueError as error:
                raise SystemExit(
                    f"requirement {requirement!r} compares non-numbers"
                ) from error
            if (operator == ">=" and left < right) or (
                operator == "<=" and left > right
            ):
                unmet.append(f"{key} is {have}, required {operator} {wanted}")
    return unmet


# --------------------------------------------------------------------------
# output checks
# --------------------------------------------------------------------------

# the ID that every run writes into its outputs: a header line of the
# receivers, a column of the analysis
RUN_ID = re.compile(
    rb'^# run-id\b[^\n]*\n|,"(?:runId|[0-9a-f-]{36})"(?=\r?$)', re.MULTILINE
)


def output_bytes(path, without=()):
    """Read an output file without the ID of the run that wrote it.

    Two runs that compute the same write the same bytes then, and so do a run
    and a reference stored before SeisSol wrote run IDs. The lines of the header
    of a receiver that state one of the names in `without` are left out as well.
    """
    content = RUN_ID.sub(b"", path.read_bytes())
    for name in without:
        line = rb"(?m)^# " + re.escape(name.encode()) + rb"\b[^\n]*\n"
        content = re.sub(line, b"", content)
    return content


def read_receiver(path):
    """Read a receiver file into column names and rows of floats.

    With fused simulations, SeisSol writes a row per sample and simulation, which
    the column SimulationIndex names. Those rows are joined into one per sample,
    with the quantities of a simulation named after it, e.g. ``v1[3]``, as
    read_analysis names them.
    """
    names = []
    rows = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.upper().startswith("VARIABLES"):
            names = re.findall(r'"([^"]*)"', stripped)
        elif stripped.startswith("#") or stripped.upper().startswith("TITLE"):
            continue
        else:
            rows.append([float(item) for item in stripped.split()])
    if "SimulationIndex" in names:
        return _join_simulations(names, rows)
    return names, rows


def quantity_of(label):
    """The quantity that a column of read_receiver holds: its label without the
    simulation it belongs to (``v1[3]`` holds v1)."""
    return label.split("[", 1)[0]


def columns_of(names, quantity):
    """The columns of read_receiver that hold `quantity`: one, or one per fused
    simulation (``v1[0]``, ``v1[1]``, ...)."""
    columns = [
        column for column, label in enumerate(names) if quantity_of(label) == quantity
    ]
    if not columns:
        raise SystemExit(f"the receivers do not record {quantity}")
    return columns


def _join_simulations(names, rows):
    """Join the rows a fused run writes per simulation into one per sample."""
    column = names.index("SimulationIndex")
    quantities = [name for i, name in enumerate(names) if i not in (0, column)]
    simulations = sorted({int(row[column]) for row in rows})
    joined = []
    for start in range(0, len(rows), len(simulations)):
        sample = rows[start : start + len(simulations)]
        if [int(row[column]) for row in sample] != simulations or any(
            row[0] != sample[0][0] for row in sample
        ):
            raise ValueError(
                f"the simulations of the sample in row {start} are not complete"
            )
        joined.append(
            [sample[0][0]]
            + [
                value
                for row in sample
                for i, value in enumerate(row)
                if i not in (0, column)
            ]
        )
    header = [
        f"{name}[{simulation}]" for simulation in simulations for name in quantities
    ]
    return [names[0]] + header, joined


def read_receiver_header(path):
    """Read the ``# name value`` lines of a receiver file's header."""
    header = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        stripped = line.strip()
        if not stripped.startswith("#"):
            if stripped and not stripped.upper().startswith(("TITLE", "VARIABLES")):
                break
            continue
        parts = stripped[1:].split()
        if len(parts) >= 2:
            header[parts[0]] = parts[1:]
    return header


# the HDF5 files of the receivers, by the kind of their text files: the end of the name of the
# file, the group in it, and the column with the numbers of the receivers, counted from zero
HDF5_RECEIVERS = {
    "receiver": ("receivers", "PointId"),
    "faultreceiver": ("faultreceivers", "ReceiverId"),
}

# what the header of a text file states about a receiver, but not the table of its kind
UNKNOWN_TO_HDF5 = {"receiver": ("cell-global-id",), "faultreceiver": ()}


def write_receivers_from_hdf5(directory, name):
    """Write the receivers of the HDF5 files of a run as the text files that SeisSol writes
    otherwise, for all that reads them from these.

    The format is the one of SeisSol to the byte, so that a comparison with a run that wrote text
    files holds every value and all that the columns beside a table state about a receiver. A
    receiver with fewer samples than the longest one of its table ends in rows without a time,
    which are left out. Returns what is wrong with the files.
    """
    import h5py
    import numpy as np

    problems = []
    for kind, (group_name, number_name) in HDF5_RECEIVERS.items():
        path = directory / f"{name}-{group_name}.h5"
        if not path.exists():
            continue
        tables, counts, columns = {}, {}, {}
        with h5py.File(path, "r") as handle:
            for key, values in handle[group_name].items():
                if not isinstance(values, h5py.Dataset):
                    # (the group holds the types of its datasets as well)
                    continue
                table = re.fullmatch(r"group(\d+)", key)
                if table is None:
                    columns[key] = values[:]
                else:
                    tables[int(table[1])] = values[:]
                    counts[int(table[1])] = values.attrs["NumberOfPoints"].item()

        rows = [tuple(map(int, row)) for row in columns["Index"]]
        held = {table: values.shape[1] for table, values in tables.items()}
        if held != counts or sorted(rows) != sorted(
            (table, row) for table, count in counts.items() for row in range(count)
        ):
            problems.append(
                f"{path.name}: its tables hold {held} rows, state {counts}, and have "
                f"{len(rows)} in Index"
            )
            continue

        # the rows of the simulations of each receiver
        receivers = {}
        for entry, number in enumerate(columns[number_name]):
            simulation = int(columns["SimulationIndex"][entry])
            receivers.setdefault(int(number) + 1, {})[simulation] = entry
        for number, simulations in sorted(receivers.items()):
            entries = [entry for _, entry in sorted(simulations.items())]
            samples = []
            for entry in entries:
                table, row = rows[entry]
                values = tables[table][:, row]
                samples.append(values[np.isfinite(values["Time"])])
            text = _receiver_text(
                kind, number, columns, entries, sorted(simulations), samples
            )
            (directory / f"{name}-{kind}-{number:05d}.dat").write_bytes(text.encode())
    return problems


def _receiver_text(kind, number, columns, entries, simulations, samples):
    """The text file of the receiver of the kind `kind` and the number `number`, whose
    simulations are in the rows `entries` of the columns beside the table and have the samples
    `samples` (ReceiverWriter::writeHeader and planText, OutputManager::initPickpointOutput and
    takePickpointText)."""
    names = list(samples[0].dtype.names)
    if len(simulations) > 1:
        names.insert(1, "SimulationIndex")
    position = columns["Coordinates"][entries[0]]
    if kind == "receiver":
        lines = [
            f'TITLE = "Temporal Signal for receiver number {number:05d}"',
            "VARIABLES = " + ",".join(f'"{name}"' for name in names),
        ]
        lines += [f"# x{d + 1}       {position[d]:.12e}" for d in range(3)]
    else:
        lines = [
            f'TITLE = "Temporal Signal for fault receiver number {number}"',
            "VARIABLES = " + " ,".join(f'"{name}"' for name in names),
        ]
        lines += [f"# x{d + 1}\t{position[d]:.16e}" for d in range(3)]
        for label, column in (
            ("face-global-id", "FaceId"),
            ("plus-cell-global-id", "PlusCellId"),
            ("plus-face-side", "PlusFaceSide"),
            ("minus-cell-global-id", "MinusCellId"),
            ("minus-face-side", "MinusFaceSide"),
        ):
            lines.append(f"# {label}\t{columns[column][entries[0]]}")
        for component, label in enumerate(("P_0", "T_s", "T_d")):
            stresses = [
                f"{columns['InitialStress'][entry][component]:.16e}"
                for entry in entries
            ]
            lines.append("\t".join([f"# {label}"] + stresses))

    for sample in zip(*samples):
        for simulation, values in zip(simulations, sample):
            digits = 15 if kind == "receiver" else 16
            row = [f"{value:.{digits}e}" for value in values.item()]
            if len(simulations) > 1:
                row.insert(1, str(simulation))
            if kind == "receiver":
                lines.append("".join(f"  {value}" for value in row))
            else:
                lines.append("".join(f"{value}\t" for value in row))
    return "\n".join(lines) + "\n"


def receiver_columns(name, simulations):
    """The receiver columns that hold ``name``, one list per fused simulation.

    With fused simulations, read_receiver names a quantity after its simulation,
    counted from zero: ``v1[0]``, ``v1[1]``, ...
    """
    if simulations <= 1:
        return [[name]]
    return [[f"{name}[{index}]"] for index in range(simulations)]


# Beyond this, a value a receiver records has no meaning in any case: a run that became
# unstable has grown past it, and in double precision it stays finite long after.
LARGEST_VALUE = 1e30


def check_outputs(
    work,
    prefix,
    require_finite,
    activity,
    expect_zero=False,
    simulations=1,
    bounds=(),
    single=False,
):
    """Check that the run produced finite output, and that it did something.

    A value past LARGEST_VALUE counts as one that is not finite. Both the
    volume receivers and the on-fault receivers are read. With
    ``expect_zero`` the demand is the opposite of activity: every value the
    volume receivers record, except the time, has to be exactly zero, as it
    must be for a zero initial state without sources. The on-fault receivers
    are left out of that demand, since friction coefficients and state
    variables are not zero on a fault at rest. ``bounds`` demands of
    columns that no value exceeds a bound, e.g. of the slip rate of a fault
    that creeps; ``single`` tells whether the run computed in single
    precision, for which a bound can have another value. With fused
    simulations, each of them has to show the activity on its own.
    """
    problems = []
    directory = work / Path(prefix).parent
    name = Path(prefix).name
    volume = sorted(directory.glob(f"{name}-receiver-*.dat"))
    fault = sorted(directory.glob(f"{name}-faultreceiver-*.dat"))
    if not volume:
        return ["no receiver output was written"]
    receivers = volume + fault

    extrema = {}
    for path in receivers:
        try:
            names, rows = read_receiver(path)
        except ValueError as error:
            problems.append(f"{path.name}: unreadable ({error})")
            continue
        if not rows:
            problems.append(f"{path.name}: no samples")
            continue
        if expect_zero and path in volume:
            nonzero = [
                (abs(value), column)
                for row in rows
                for column, value in enumerate(row[1:], start=1)
                if value != 0.0
            ]
            if nonzero:
                size, column = max(nonzero)
                name = names[column] if column < len(names) else str(column)
                problems.append(
                    f"{path.name}: {len(nonzero)} nonzero values where zero is "
                    f"required, largest |{name}| = {size:.3g}"
                )
        blew_up = False
        for row in rows:
            for column, value in enumerate(row):
                name = names[column] if column < len(names) else str(column)
                # (written so that NaN fails as well)
                if require_finite and not abs(value) <= LARGEST_VALUE:
                    problems.append(
                        f"{path.name}: {name} is {value:g} at t = {row[0]:g} s: "
                        "the run blew up"
                    )
                    blew_up = True
                    break
                extrema[name] = max(extrema.get(name, 0.0), abs(value))
            if blew_up:
                break

    for demand in activity:
        # "SRs|SRd:1e-6" is satisfied by either column; which fault direction
        # carries the slip depends on the orientation convention, which the
        # check has no business assuming
        names, _, threshold = demand.partition(":")
        threshold = float(threshold)
        candidates = names.split("|")
        seen = [
            [
                extrema[column]
                for candidate in candidates
                for column in receiver_columns(candidate, simulations)[simulation]
                if column in extrema
            ]
            for simulation in range(max(simulations, 1))
        ]
        if not any(seen):
            problems.append(
                f"activity check wants {names!r}, which the receivers do not "
                f"contain (have: {', '.join(sorted(extrema))})"
            )
            continue
        for simulation, values in enumerate(seen):
            which = f"simulation {simulation}: " if simulations > 1 else ""
            if not values:
                problems.append(f"{which}the receivers do not contain {names!r}")
            elif max(values) <= threshold:
                # a case that runs cleanly but never excites anything tests nothing
                problems.append(
                    f"{which}max |{names}| is {max(values):g}, expected more "
                    f"than {threshold:g}"
                )

    for demand in bounds:
        # "v1|v2:1e-12" bounds both columns, "v1|v2:1e-12:1e-4" by another
        # value in single precision
        names, *values = demand.split(":")
        bound = values[-1 if single else 0]
        for name in names.split("|"):
            for (column,) in receiver_columns(name, simulations):
                if column not in extrema:
                    problems.append(f"the receivers do not contain {column!r}")
                elif extrema[column] > float(bound):
                    problems.append(
                        f"max |{column}| is {extrema[column]:g}, expected at most "
                        f"{bound}"
                    )
    return problems


# the indices of the velocities among the quantities of the analysis, by equation system; the
# others are stresses or pressures (see the Quantities of the materials in src/Equations)
ANALYSIS_VELOCITIES = {
    "elastic": (6, 7, 8),
    "anisotropic": (6, 7, 8),
    "viscoelastic": (6, 7, 8),
    "poroelastic": (6, 7, 8, 10, 11, 12),
    "acoustic": (1, 2, 3),
    "viscoacoustic": (1, 2, 3),
}


def read_analysis(path, velocities=()):
    """Read ``<prefix>-analysis.csv``, which SeisSol writes at the end of a run.

    The file holds one row per quantity, norm and simulation. SeisSol writes it
    through its CSV table, which quotes text, so the norm comes in quotes, and
    writes every number in its shortest exact form. The columns are read by
    their names. With fused simulations, a quantity is named after its
    simulation as well, e.g. ``3[5]``, so that the largest error over the
    quantities is the largest over the simulations, too.

    A quantity the wave does not excite, e.g. a stress component off the plane
    of a plane wave along an axis, has no relative error: SeisSol divides by the
    zero norm of its analytical solution and writes inf or nan. Its relative
    norms are left out; its deviation from zero stays in the absolute ones. So
    are they where the norm of its analytical solution, the absolute norm over
    the relative one, is the rounding of the eigenvectors of the wave, below
    1e-8 of the largest of the quantities of its kind, the velocities (the
    indices `velocities`) or the stresses and pressures: the memory variables
    of an anelastic material, and the fluid of a porous one, leave such
    rounding in components that the waves of an elastic solid leave zero.
    """
    norms = {}
    with path.open(encoding="utf-8", newline="") as stream:
        rows = [
            {key.strip(): value.strip() for key, value in row.items()}
            for row in csv.DictReader(stream)
        ]
    fused = len({row.get("simulation_index", "0") for row in rows}) > 1
    for row in rows:
        variable = row["variable"]
        if fused:
            variable = f"{variable}[{row['simulation_index']}]"
        norms.setdefault(row["norm"], {})[variable] = float(row["error"])
    for norm in [name for name in norms if name.endswith("_rel")]:
        absolute = norms.get(norm.removesuffix("_rel"), {})
        norms[norm] = {
            variable: value
            for variable, value in norms[norm].items()
            if math.isfinite(value)
            or not math.isfinite(absolute.get(variable, math.nan))
        }
        # the norms of the analytical solution, by the kind of the quantity
        analytical = {
            variable: absolute[variable] / value
            for variable, value in norms[norm].items()
            if variable in absolute and math.isfinite(value) and value > 0.0
        }

        def kind(variable):
            return int(variable.split("[")[0]) in velocities

        largest = {}
        for variable, value in analytical.items():
            largest[kind(variable)] = max(largest.get(kind(variable), 0.0), value)
        norms[norm] = {
            variable: value
            for variable, value in norms[norm].items()
            if variable not in analytical
            or analytical[variable] > 1e-8 * largest[kind(variable)]
        }
    return norms


def check_analysis(work, prefix, thresholds_file, key, record, equations=None):
    """Judge the analytical error, or record it when no threshold is set."""
    path = work / f"{prefix}-analysis.csv"
    if not path.exists():
        return [
            "no analysis output; the initial condition has no analytical solution"
        ], {}
    norms = read_analysis(path, ANALYSIS_VELOCITIES.get(equations, ()))
    observed = {norm: max(values.values()) for norm, values in norms.items() if values}

    table = json.loads(Path(thresholds_file).read_text(encoding="utf-8"))
    wanted = table.get("entries", {}).get(key)
    if wanted is None:
        print(
            f"no thresholds for {key}; observed "
            + ", ".join(f"{n}={v:.6g}" for n, v in sorted(observed.items()))
        )
        return [], observed

    problems = []
    for norm, limit in sorted(wanted.items()):
        seen = observed.get(norm)
        if seen is None:
            problems.append(f"{norm} is not in the analysis output")
        elif limit is None:
            # recorded, not judged: a threshold nobody measured is a threshold
            # that either passes everything or fails on the first compiler
            print(f"{key} {norm} = {seen:.6g} (no threshold set)")
        elif seen > limit:
            problems.append(f"{norm} is {seen:.6g}, above the threshold {limit:.6g}")
    if record:
        print("record:", json.dumps({key: observed}))
    return problems, observed


# the receivers a comparison may be restricted to, by the kinds of their files
RECEIVER_KINDS = {
    "all": ("receiver", "faultreceiver"),
    "volume": ("receiver",),
    "fault": ("faultreceiver",),
}


# the columns that hold the components of one vector or tensor
COMPONENTS = (
    ("SRs", "SRd"),
    ("Sls", "Sld"),
    ("T_s", "T_d"),
    ("Ts0", "Td0"),
    ("v1", "v2", "v3"),
    ("v1_f", "v2_f", "v3_f"),
    ("s_xx", "s_yy", "s_zz", "s_xy", "s_yz", "s_xz"),
    ("eps_xx", "eps_yy", "eps_zz", "eps_xy", "eps_yz", "eps_xz"),
)


def receiver_files(root, prefix, kinds=RECEIVER_KINDS["all"]):
    """The receiver files of a run of the kinds ``kinds``, by file name; without
    those that a restart has moved out of the way of its own."""
    directory = root / Path(prefix).parent
    name = Path(prefix).name
    found = {}
    for kind in kinds:
        for path in directory.glob(f"{name}-{kind}-*.dat"):
            if ".bak_" not in path.name:
                found[path.name] = path
    return found


def components_of(names, column, vectors=COMPONENTS):
    """The columns of read_receiver with the components of the vector or tensor
    that `column` belongs to, of the same simulation; else, `column` alone."""
    quantity = quantity_of(names[column])
    simulation = names[column].removeprefix(quantity)
    for components in vectors:
        if quantity in components:
            labels = [f"{component}{simulation}" for component in components]
            return [index for index, name in enumerate(names) if name in labels]
    return [column]


def compare_receivers(
    reference,
    candidate,
    prefix,
    tolerance,
    floor,
    kinds=RECEIVER_KINDS["all"],
    negate=(),
    scale="value",
    until=None,
    restarted=None,
    columns=(),
    decay=0.0,
):
    """Compare two runs' receiver output.

    With a tolerance of zero the files are compared byte for byte, which is the
    only way to state bit identity about an ASCII output. A mismatch is then
    quantified anyway, because a difference of 1e-16 and one of 1e-3 call for
    completely different investigations.

    The columns named in `negate` are compared with the opposite sign of the
    candidate, for runs that state a quantity in a frame of the other
    orientation. A difference is relative to the larger of the two values,
    or with `scale` "column", to the largest value of the column in the
    reference file, so that rounding in a value that passes through zero does
    not count as a difference of order one. With `scale` "vector", it is
    relative to the largest value of all components of the vector or tensor,
    whose rounding even the smallest of them takes.

    With `until`, the candidate ends at this time, and has the samples of the
    reference up to then.

    With `restarted`, the candidate went on from a checkpoint of the reference.
    Its on-fault receivers have files of their own from there on, which are
    compared with the samples of the reference at their times. The first one
    evaluates the unknowns of the checkpoint, whereas the reference has the
    prediction of the step before for that time: the two agree up to the error
    of the discretization, for which `restarted` is the tolerance. It is relative
    to the largest value at that time in all receivers, of all components of a
    vector: a first sample without the wave field would be off by one.

    With `columns`, only the quantities of these names are compared, as for two
    materials that have no others in common.

    With `decay`, everything in the candidate is that of the reference times
    exp(-decay t) (a sponge with this rate everywhere).
    """
    problems = []
    worst = {}
    firsts = []

    left = receiver_files(reference, prefix, kinds)
    right = receiver_files(candidate, prefix, kinds)
    if not left:
        return ["the reference run wrote no receiver output"], worst
    missing = sorted(set(left) - set(right))
    extra = sorted(set(right) - set(left))
    if missing:
        problems.append(f"missing in the candidate: {', '.join(missing)}")
    if extra:
        problems.append(f"only in the candidate: {', '.join(extra)}")

    # where one of the runs wrote an HDF5 file, what its table does not state is not compared
    without = {
        kind: UNKNOWN_TO_HDF5[kind]
        for kind, (group, _) in HDF5_RECEIVERS.items()
        if any(
            (root / f"{prefix}-{group}.h5").exists() for root in (reference, candidate)
        )
    }

    identical = True
    for name in sorted(set(left) & set(right)):
        kind = "faultreceiver" if "-faultreceiver-" in name else "receiver"
        unknown = without.get(kind, ())
        same = output_bytes(left[name], unknown) == output_bytes(right[name], unknown)
        if same and not negate and not decay:
            continue
        identical = False
        if tolerance == 0.0:
            # what the headers state is part of the output, which the values below do not show
            headers = [read_receiver_header(side[name]) for side in (left, right)]
            differing = sorted(
                key
                for key in set(headers[0]) | set(headers[1])
                if key not in ("run-id", *unknown)
                and headers[0].get(key) != headers[1].get(key)
            )
            if differing:
                problems.append(f"{name}: the headers differ in {', '.join(differing)}")
        names, rows_left = read_receiver(left[name])
        _, rows_right = read_receiver(right[name])
        if until is not None:
            # a volume receiver has no sample at the end of a run, a fault receiver does
            last = kind == "faultreceiver"
            rows_left = [
                row for row in rows_left if row[0] < until or (last and row[0] == until)
            ]
        others, rows_right = read_receiver(right[name])
        if columns:
            kept = [
                [0, *(c for quantity in columns for c in columns_of(labels, quantity))]
                for labels in (names, others)
            ]
            names, others = (
                [labels[column] for column in keep]
                for labels, keep in zip((names, others), kept)
            )
            rows_left, rows_right = (
                [[row[column] for column in keep] for row in rows]
                for rows, keep in zip((rows_left, rows_right), kept)
            )
            if names != others:
                problems.append(f"{name}: the runs have other simulations")
                continue
        if restarted is not None and "-faultreceiver-" in name:
            times = {row[0]: index for index, row in enumerate(rows_left)}
            start = times.get(rows_right[0][0]) if rows_right else None
            if start is None:
                problems.append(f"{name}: does not start at a sample of the reference")
                continue
            firsts.append((names, rows_left[start], rows_right[0]))
            rows_left, rows_right = rows_left[start + 1 :], rows_right[1:]
        if len(rows_left) != len(rows_right):
            problems.append(
                f"{name}: {len(rows_left)} samples against {len(rows_right)}"
            )
            continue
        if decay:
            rows_left = [
                [row[0]] + [value * math.exp(-decay * row[0]) for value in row[1:]]
                for row in rows_left
            ]
        signs = [-1.0 if quantity_of(label) in negate else 1.0 for label in names]
        largest = [
            max((abs(row[column]) for row in rows_left), default=0.0)
            for column in range(len(names))
        ]
        if scale == "vector":
            largest = [
                max(largest[other] for other in components_of(names, column))
                for column in range(len(names))
            ]
        for row_left, row_right in zip(rows_left, rows_right):
            for column, (a, b) in enumerate(zip(row_left, row_right)):
                label = names[column] if column < len(names) else str(column)
                if column < len(signs):
                    b *= signs[column]
                if scale != "value" and column < len(largest):
                    denominator = max(largest[column], floor)
                else:
                    denominator = max(abs(a), abs(b), floor)
                relative = abs(a - b) / denominator
                worst[label] = max(worst.get(label, 0.0), relative)

    # (the normal traction can be nothing but an error of the method, by symmetry)
    vectors = (("T_s", "T_d", "P_n"), *COMPONENTS)
    for names, expected, observed in firsts:
        for column, label in enumerate(names):
            largest = max(
                abs(row[other])
                for _, row, _ in firsts
                for other in components_of(names, column, vectors)
            )
            difference = abs(expected[column] - observed[column])
            worst[f"first {label}"] = max(
                worst.get(f"first {label}", 0.0), difference / max(largest, floor)
            )

    if identical:
        print("receiver output is byte for byte identical")
    else:
        summary = ", ".join(
            f"{label}={value:.3g}" for label, value in sorted(worst.items())
        )
        print(f"largest relative differences: {summary}")
        exceeded = {
            label: value
            for label, value in worst.items()
            if value > (restarted if label.startswith("first ") else tolerance)
        }
        if exceeded:
            of_first = f" (first samples: {restarted:.3g})" if firsts else ""
            problems.append(
                f"relative difference above the tolerance {tolerance:.3g}{of_first}: "
                + ", ".join(
                    f"{label}={value:.3g}" for label, value in sorted(exceeded.items())
                )
            )
    return problems, worst


def read_energies(path):
    """The energy output of a run (EnergyOutput.cpp): per quantity and
    simulation, the times and the values, in the order written."""
    series = {}
    with Path(path).open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            key = (row["variable"], int(row["simulation_index"]))
            times, values = series.setdefault(key, ([], []))
            times.append(float(row["time"]))
            values.append(float(row["measurement"]))
    return series


def read_elementwise(path):
    """An output of values per cell, of the fault, the free surface or the wave
    field (e.g. prefix-fault.xdmf, written with the posix backend): the times
    of its steps, the centroids of its triangles or tetrahedra and, per
    attribute, its values, a row per step and a column per cell."""
    import xml.etree.ElementTree as ElementTree

    import numpy as np

    path = Path(path)
    grids = ElementTree.parse(path).getroot().findall(".//Grid[@GridType='Uniform']")
    times = [float(grid.find("Time").get("Value")) for grid in grids]

    def binary(item):
        kind = {"Float": "f", "Int": "i", "UInt": "u"}[item.get("NumberType")]
        dtype = np.dtype(f"<{kind}{item.get('Precision')}")
        if item.get("Format") != "Binary":
            raise SystemExit(f"{path.name}: only binary data items are understood")
        return np.fromfile(path.parent / item.text.strip(), dtype=dtype)

    first = grids[0]
    topology = first.find("Topology")
    corners = {"Triangle": 3, "Tetrahedron": 4}[topology.get("TopologyType")]
    cells = binary(topology.find("DataItem")).reshape(-1, corners)
    vertices = binary(first.find("Geometry/DataItem")).reshape(-1, 3)
    attributes = {}
    for attribute in first.findall("Attribute"):
        # a series is a hyperslab of a binary item that holds all steps
        items = attribute.findall(".//DataItem")
        if items[0].get("ItemType") != "HyperSlab":
            continue
        values = binary(items[-1])
        attributes[attribute.get("Name")] = values.reshape(-1, cells.shape[0])[
            : len(times)
        ]
    return times, vertices[cells].mean(axis=1), attributes


def read_field_output(path):
    """An output of the wave field or of the free surface: the times of its
    steps, its points, by cell, and per field its values by step, cell and
    point. One of values per cell (Xdmf) has a single point in each, its
    centroid; one of nodal values (VTKHDF) is read from a file that holds all
    of its steps."""
    import numpy as np

    path = Path(path)
    if path.suffix == ".xdmf":
        times, centroids, attributes = read_elementwise(path)
        fields = {name: values[:, :, None] for name, values in attributes.items()}
        return np.array(times), centroids[:, None, :], fields

    import h5py

    with h5py.File(path, "r") as handle:
        grid = handle["VTKHDF"]
        times = grid["Steps/Values"][:]
        cells = int(grid["NumberOfCells"][0])
        points = grid["Points"][:].reshape(cells, -1, 3)
        # (the group holds the types of the fields as well)
        fields = {
            name: values[:].reshape(times.size, cells, -1)
            for name, values in grid["PointData"].items()
            if isinstance(values, h5py.Dataset)
        }
    return times, points, fields


def elementwise_receivers(times, attributes, simulation, count):
    """The triangles of the elementwise fault output as fault receivers, as
    read_receiver and read_receiver_header give them, of the simulation
    `simulation` of `count`: the names of the columns, the rows, a step
    each, and the initial traction in the fault frame that the header of a
    fault receiver states."""
    suffix = f"-{simulation}" if count > 1 else ""
    names = sorted(
        name[: len(name) - len(suffix)]
        for name in attributes
        if name.endswith(suffix) and (count > 1 or "-" not in name)
    )
    triangles = next(iter(attributes.values())).shape[1]
    receivers = []
    for triangle in range(triangles):
        columns = [attributes[f"{name}{suffix}"][:, triangle] for name in names]
        rows = [
            [time] + [float(column[k]) for column in columns]
            for k, time in enumerate(times)
        ]
        header = {
            name: [repr(float(attributes[f"{source}{suffix}"][0, triangle]))]
            for name, source in (("T_s", "Ts0"), ("T_d", "Td0"))
        }
        receivers.append((["Time"] + names, rows, header))
    return receivers


def energy_file(root, prefix):
    """The energy output of a run with the output prefix `prefix`."""
    return Path(root) / f"{prefix}-energy.csv"


def join_sponge(series):
    """The energies `series` of a run with a sponge (docs/sponge.rst) for the
    whole domain: the quantities of the medium and those of the sponge, which
    have the prefix sponge_, added; and the names of those that either of the
    two has nothing of."""
    prefix = "sponge_"
    joined = {}
    one_sided = set()
    for (name, simulation), (times, values) in series.items():
        if name.startswith(prefix):
            continue
        sponge = series.get((prefix + name, simulation))
        if sponge is not None:
            if any(values) != any(sponge[1]):
                one_sided.add(name)
            values = [a + b for a, b in zip(values, sponge[1])]
        joined[(name, simulation)] = (times, values)
    return joined, one_sided


def compare_energies(reference, candidate, prefix, tolerance):
    """Compare the energy output of two runs, each quantity relative to its
    largest value in the reference. SeisSol sums exactly over the cells and the
    faces: where the waves of the two runs are the same, so are the energies,
    whatever the number of ranks and threads; hence a tolerance of zero.

    Where the waves differ by rounding, the momentum is reported, but not
    judged: the two sides of a fault, and the two halves of a wave, carry
    opposite momenta, and what is left of their sum is the rounding of the
    waves. So it only counts with a tolerance of zero.

    If only the candidate has a sponge, its energies in the medium and in the
    sponge have to add up to those of the reference, and be some of each."""
    problems = []
    worst = {}
    left_path = energy_file(reference, prefix)
    right_path = energy_file(candidate, prefix)
    for path, role in ((left_path, "reference"), (right_path, "candidate")):
        if not path.exists():
            return [f"the {role} run wrote no energy output"], worst
    left, right = read_energies(left_path), read_energies(right_path)
    if len(right) > len(left):
        right, one_sided = join_sponge(right)
        if one_sided:
            problems.append(
                f"in the medium or in the sponge alone: {', '.join(sorted(one_sided))}"
            )
    if set(left) != set(right):
        problems.append(
            "the runs output other energies: " f"{sorted(set(left) ^ set(right))}"
        )
    for key in sorted(set(left) & set(right)):
        (times_left, values_left), (times_right, values_right) = left[key], right[key]
        if times_left != times_right:
            problems.append(f"{key[0]}: the runs output it at other times")
            continue
        scale = max((abs(value) for value in values_left), default=0.0)
        largest = max(
            (abs(a - b) for a, b in zip(values_left, values_right)), default=0.0
        )
        relative = largest / scale if scale > 0.0 else largest
        name = f"energy:{key[0]}" + (f"[{key[1]}]" if key[1] else "")
        worst[name] = relative
    exceeded = {
        name: value
        for name, value in worst.items()
        if value > tolerance
        and (tolerance == 0 or not name.startswith("energy:momentum"))
    }
    if exceeded:
        problems.append(
            f"energies differ by more than {tolerance:.3g}: "
            + ", ".join(
                f"{name}={value:.3g}" for name, value in sorted(exceeded.items())
            )
        )
    else:
        print(
            "energies agree to "
            + ", ".join(f"{name}={value:.3g}" for name, value in sorted(worst.items()))
        )
    return problems, worst


def simulation_columns(names, rows, simulation):
    """The time and the quantities of one simulation of a receiver file.

    read_receiver names the quantities of a run of several simulations after
    them, e.g. ``v1[3]``; those of a run of a single one keep their plain names,
    and are its simulation 0. The quantities are returned under their plain
    names, so that the simulations of two runs line up whatever their number.
    """
    suffix = f"[{simulation}]"
    several = any(name.endswith("]") for name in names[1:])
    columns = [
        (index, name.removesuffix(suffix) if several else name)
        for index, name in enumerate(names)
        if index > 0 and (name.endswith(suffix) if several else simulation == 0)
    ]
    if not columns:
        raise ValueError(f"there is no simulation {simulation}")
    labels = [names[0]] + [label for _, label in columns]
    return labels, [[row[0]] + [row[index] for index, _ in columns] for row in rows]


def compare_simulations(
    reference, candidate, prefix, pairs, tolerance, floor, kinds=RECEIVER_KINDS["all"]
):
    """Compare single simulations of two runs.

    A pair ``(r, c)`` holds the simulation ``c`` of the candidate against the
    simulation ``r`` of the reference, in every receiver file. The two runs may
    compute different numbers of simulations, and lay them out differently in
    the cells, so their files are not comparable byte for byte; a tolerance of
    zero demands identical values instead.
    """
    problems = []
    worst = {}
    left = receiver_files(reference, prefix, kinds)
    right = receiver_files(candidate, prefix, kinds)
    if not left:
        return ["the reference run wrote no receiver output"], worst
    missing = sorted(set(left) - set(right))
    extra = sorted(set(right) - set(left))
    if missing:
        problems.append(f"missing in the candidate: {', '.join(missing)}")
    if extra:
        problems.append(f"only in the candidate: {', '.join(extra)}")

    for name in sorted(set(left) & set(right)):
        names_left, rows_left = read_receiver(left[name])
        names_right, rows_right = read_receiver(right[name])
        for simulation_left, simulation_right in pairs:
            which = f"{name}, simulation {simulation_right} against {simulation_left}"
            try:
                labels, values_left = simulation_columns(
                    names_left, rows_left, simulation_left
                )
                labels_right, values_right = simulation_columns(
                    names_right, rows_right, simulation_right
                )
            except ValueError as error:
                problems.append(f"{which}: {error}")
                continue
            if labels != labels_right:
                problems.append(f"{which}: the columns differ")
                continue
            if len(values_left) != len(values_right):
                problems.append(
                    f"{which}: {len(values_left)} samples against {len(values_right)}"
                )
                continue
            for row_left, row_right in zip(values_left, values_right):
                for label, a, b in zip(labels, row_left, row_right):
                    relative = abs(a - b) / max(abs(a), abs(b), floor)
                    worst[label] = max(worst.get(label, 0.0), relative)

    if not any(worst.values()):
        print("the simulations are identical")
    else:
        summary = ", ".join(
            f"{label}={value:.3g}" for label, value in sorted(worst.items())
        )
        print(f"largest relative differences: {summary}")
    exceeded = {label: value for label, value in worst.items() if value > tolerance}
    if exceeded:
        problems.append(
            f"relative difference above the tolerance {tolerance:.3g}: "
            + ", ".join(
                f"{label}={value:.3g}" for label, value in sorted(exceeded.items())
            )
        )
    return problems, worst


def simulation_pair(text):
    """Parse ``r:c``, a simulation of the reference and one of the candidate."""
    reference, separator, candidate = text.partition(":")
    if not separator:
        raise argparse.ArgumentTypeError(
            f"{text!r} is not a pair REFERENCE:CANDIDATE of simulations"
        )
    return int(reference), int(candidate)


# --------------------------------------------------------------------------
# running
# --------------------------------------------------------------------------


# SeisSol's own report of a parameter it does not understand. Turned into a
# failure here: a misspelt key otherwise runs with the default and the case
# verifies something other than what it claims.
UNKNOWN_PARAMETER = re.compile(
    r"The field\s+(\S+)\s+in\s+(\S*)\s*was given in the parameter file, "
    r"but is unknown to SeisSol"
)
TIMESTEP_LINE = re.compile(r"Minimum timestep[^:]*:\s*([-+0-9.eE]+)\s*(\S*?)s\b")
SI_PREFIXES = {
    "": 1.0,
    "m": 1e-3,
    "\u00b5": 1e-6,
    "u": 1e-6,
    "n": 1e-9,
    "p": 1e-12,
}


CLUSTER_LINE = re.compile(r"info \d+ : (\d+) : (\d+) , (\d+) *$", re.M)

# how many times fewer cell updates than with global time stepping the clusters
# take
SPEEDUP_LINE = re.compile(r"elementwise LTS; (\S+) clustered LTS")


def check_log(log, timestep, lts=False, speedup=None):
    """Check what only the log can tell: the parameters and the time step, or
    with local time stepping, that the cells fall into more than one cluster,
    or that the clusters save as many cell updates as `speedup` says."""
    problems = []

    unknown = sorted(
        {
            f"{section}.{field}" if section else field
            for field, section in UNKNOWN_PARAMETER.findall(log)
        }
    )
    if unknown:
        problems.append(f"parameters unknown to SeisSol: {', '.join(unknown)}")

    if lts:
        # the histogram of the clusters, a line "cluster : cells , rupture
        # faces" each, follows its heading
        _, _, histogram = log.partition("Cluster histogram (cells, DR faces):")
        clusters = [
            int(cluster)
            for cluster, cells, _ in CLUSTER_LINE.findall(
                histogram.split("Simulations:")[0]
            )
            if int(cells) > 0
        ]
        if len(clusters) < 2 and speedup != 1:
            problems.append(
                "local time stepping put the cells in a single cluster, so that "
                "the case steps as with global time stepping"
            )
        if speedup is not None:
            reported = SPEEDUP_LINE.findall(log)
            # the log prints six digits
            if not reported or abs(float(reported[-1]) - speedup) > 1e-5 * speedup:
                problems.append(
                    f"global time stepping takes {reported[-1] if reported else '?'} "
                    f"times the cell updates of the clusters, not {speedup:g} times"
                )
    elif timestep is not None:
        matches = TIMESTEP_LINE.findall(log)
        if not matches:
            problems.append(
                "the log does not report the time step, so the requested width "
                "cannot be confirmed"
            )
        else:
            # the last report is the effective one; with a wiggle factor
            # SeisSol reports the step before and after applying it
            value, prefix = matches[-1]
            if prefix not in SI_PREFIXES:
                problems.append(f"cannot interpret the time step unit {prefix!r}s")
            else:
                effective = float(value) * SI_PREFIXES[prefix]
                # the value is printed with four decimals after the prefix,
                # which bounds how closely it can be compared
                if abs(effective - timestep) > 1e-5 * timestep:
                    problems.append(
                        f"the time step is {effective:.6g} s, not the requested "
                        f"{timestep:.6g} s: FixTimeStep only caps the step, and the "
                        "CFL limit of this mesh, material and order is below it"
                    )
    return problems


def check_summary(work, prefix, expectations):
    """Check values of the run summary (``PATH=VALUE``, the path through the keys separated by
    dots), e.g. the number of cell updates, which tells how many time steps the run took.
    """
    if not expectations:
        return []
    path = work / f"{prefix}-summary.json"
    try:
        summary = json.loads(path.read_text())
    except (OSError, ValueError) as error:
        return [f"cannot read the run summary {path}: {error}"]
    problems = []
    for expectation in expectations:
        key, _, expected = expectation.partition("=")
        value = summary
        for part in key.split("."):
            if not isinstance(value, dict) or part not in value:
                value = None
                break
            value = value[part]
        if value is None:
            problems.append(f"the run summary has no {key}")
        elif float(value) != float(expected):
            problems.append(f"the run summary has {key} = {value}, not {expected}")
    return problems


def check_quantities(work, prefix, expectations):
    """Check which quantities an Xdmf output of the run holds (``OUTPUT=NAME NAME ...``), next to
    what every output writes about its cells.
    """
    about_cells = {"partition", "clustering", "global-id", "config"}
    problems = []
    for expectation in expectations:
        output, _, names = expectation.partition("=")
        path = work / f"{prefix}-{output}.xdmf"
        try:
            text = path.read_text(encoding="utf-8")
        except OSError as error:
            problems.append(f"cannot read the output {path}: {error}")
            continue
        found = set(re.findall(r'<Attribute Name="([^"]+)"', text)) - about_cells
        if found != set(names.split()):
            problems.append(
                f"the output {output} holds {', '.join(sorted(found)) or 'nothing'}, "
                f"not {', '.join(sorted(names.split()))}"
            )
    return problems


def files_below(directory):
    """All files in ``directory`` and below, by their paths relative to it."""
    return {
        path.relative_to(directory).as_posix()
        for path in directory.rglob("*")
        if path.is_file()
    }


def check_files(work, prefix, before):
    """Check that the run summary lists the files the run has written next to it, all of them and no
    others. The short runs before it (VertexWeightCycles) have summaries of their own. ``before``
    holds the files which were there before the run (see files_below).
    """
    directory = work / Path(prefix).parent
    cycles = directory.glob(f"{Path(prefix).name}-cycle*-summary.json")
    entries = []
    for path in [work / f"{prefix}-summary.json", *sorted(cycles)]:
        try:
            entries += json.loads(path.read_text(encoding="utf-8"))["files"]
        except (OSError, ValueError, KeyError) as error:
            return [
                f"cannot read the files of the run from its summary {path}: {error!r}"
            ]
    present = files_below(directory)
    listed = [entry["path"] for entry in entries]
    problems = []
    twice = sorted({name for name in listed if listed.count(name) > 1})
    if twice:
        problems.append(f"the run summary lists files more than once: {twice}")
    absent = sorted(set(listed) - present)
    if absent:
        problems.append(f"the run summary lists files that do not exist: {absent}")
    unlisted = sorted(present - before - set(listed))
    if unlisted:
        problems.append(f"the run summary lacks files that the run wrote: {unlisted}")
    # a run replaces what an earlier one left, continues it, or keeps it as a backup
    for entry in entries:
        name = entry["path"]
        if entry.get("continued", False) and name not in before:
            problems.append(f"the run summary has {name} continued, which is new")
        if entry.get("backup", False) and name in before:
            problems.append(f"the run summary has {name} as a backup made by this run")
        if (entry["format"] == "binary") != bool(entry.get("datasets")):
            problems.append(f"the run summary does not tell what {name} holds: {entry}")
    return problems


def available_cpus():
    """The number of CPUs this process may run on, or of all of them where that is unknown."""
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1


def available_cores():
    """The number of cores this process may run on: an OpenMP thread at the place of a core takes
    all of its CPUs (its hardware threads). Where the topology is unknown, the number of CPUs.
    """
    try:
        cpus = os.sched_getaffinity(0)
    except AttributeError:
        return available_cpus()
    cores = set()
    for cpu in cpus:
        topology = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
        try:
            package = (topology / "physical_package_id").read_text(encoding="utf-8")
            core = (topology / "core_id").read_text(encoding="utf-8")
        except OSError:
            return len(cpus)
        cores.add((package.strip(), core.strip()))
    return len(cores)


def record(path, payload):
    """Writes what a check measured as JSON to `path`, if there is one."""
    if path is None:
        return
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def started_processes(pid):
    """The process, and all processes that it has started, directly or through others (on Linux)."""
    children = {}
    for stat in Path("/proc").glob("[0-9]*/stat"):
        try:
            # behind the name of the program, which may hold anything: the state and the parent
            parent = stat.read_text(errors="replace").rpartition(")")[2].split()[1]
        except OSError:
            continue  # over in the meantime
        children.setdefault(int(parent), []).append(int(stat.parent.name))
    processes, new = [], [pid]
    while new:
        processes.extend(new)
        new = [child for process in new for child in children.get(process, [])]
    return processes


def write_stacks(pid, log):
    """Writes the stacks of all threads of a run to its log, as far as the debugger gets at them."""
    debugger = shlex.split(os.environ.get("SEISSOL_CASE_DEBUGGER", "gdb"))
    for process in started_processes(pid):
        log.write(f"\nThe stacks of process {process}:\n".encode())
        log.flush()
        command = [*debugger, "-batch", "-ex", "thread apply all backtrace"]
        try:
            subprocess.run(
                [*command, "-p", str(process)],
                check=False,
                stdin=subprocess.DEVNULL,
                stdout=log,
                stderr=subprocess.STDOUT,
                timeout=300,
            )
        except (OSError, subprocess.TimeoutExpired) as error:
            log.write(f"{error}\n".encode())
            log.flush()


def run_logged(command, path, **arguments):
    """
    Runs a command whose output (both streams) goes to a file, from its start on: CTest ends a run
    that hangs, and then this is all that tells where it was. If it takes longer than
    SEISSOL_CASE_STACKS_AFTER seconds (from the environment), the stacks of its threads go there too.

    Returns its exit code and the output.
    """
    limit = float(os.environ.get("SEISSOL_CASE_STACKS_AFTER") or "inf")
    with open(path, "wb") as log:
        with subprocess.Popen(
            command, stdout=log, stderr=subprocess.STDOUT, **arguments
        ) as run:
            try:
                run.wait(limit if limit < math.inf else None)
            except subprocess.TimeoutExpired:
                write_stacks(run.pid, log)
    return run.returncode, path.read_bytes()


def run_ranks(command, path, ranks, cwd, env):
    """
    Runs a command that starts `ranks` ranks, as run_logged does; several ranks get a directory of
    their own for the memory that they share.

    Open MPI names the files of this memory after the node, the user and a number of 16 bits for the
    run, a hash of the process id of mpiexec. Two runs at the same time that get the same number
    write into each other's memory: where CTest had started dozens of them side by side, one crashed
    in an MPI_Allreduce, and another one waited in MPI_Init until its time was up.
    """
    if ranks == 1 or not os.access(SHARED_MEMORY, os.W_OK):
        return run_logged(command, path, cwd=cwd, env=env)
    with tempfile.TemporaryDirectory(prefix="seissol-", dir=SHARED_MEMORY) as directory:
        # for the messages of Open MPI 5, for those of Open MPI 4, and for the windows of both
        own = {
            f"OMPI_MCA_{part}_backing_directory": directory
            for part in ("btl_sm", "btl_vader", "osc_sm")
        }
        return run_logged(command, path, cwd=cwd, env={**own, **env})


def _command_run(args):
    if args.expect_zero and args.activity:
        raise SystemExit("--expect-zero and --activity contradict each other")
    capabilities = json.loads(Path(args.capabilities).read_text(encoding="utf-8"))
    result = {
        "name": args.name,
        "requirements": args.require,
        "capabilities": capabilities,
    }

    unmet = unmet_requirements(capabilities, args.require)
    if unmet:
        result["status"] = "skipped"
        result["reason"] = unmet
        record(args.result, result)
        print(f"skipped: {'; '.join(unmet)}")
        return SKIP_RETURN_CODE

    work = Path(args.work_dir)
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)

    case_dir = Path(args.case_dir)
    parameters = ParameterFile((case_dir / args.parameters).read_text(encoding="utf-8"))

    # file names and overrides may depend on the build, e.g. the material file
    # differs per equation system; a file this suite does not yet provide for
    # the configuration is a gap in the suite, reported as a skip
    substitutions = {key: str(value) for key, value in capabilities.items()}
    files = [name.format(**substitutions) for name in args.file]
    # what only a build with anelastic mechanisms reads comes first, so that a
    # case may override it; elsewhere it is not even part of the inputs
    anelastic = args.set_anelastic if int(capabilities.get("mechanisms", 0)) > 0 else []
    overrides = [entry.format(**substitutions) for entry in anelastic + args.set]
    if args.config_map:
        overrides.append(f"equations.ConfigMap='{'; '.join(args.config_map)}'")
    restart_overrides = [entry.format(**substitutions) for entry in args.restart_set]
    missing = [name for name in files if not (case_dir / name).exists()]
    if missing:
        result["status"] = "skipped"
        result["reason"] = [f"the suite has no {name} yet" for name in missing]
        record(args.result, result)
        print("skipped: " + "; ".join(result["reason"]))
        return SKIP_RETURN_CODE
    for name in files:
        shutil.copy(case_dir / name, work / Path(name).name)
    if args.output_points is not None:
        placed = output_points(args.mesh, args.output_points)
        for name, points in zip(("receiver.dat", "faultreceiver.dat"), placed):
            (work / name).write_text(
                "".join(" ".join(map(repr, map(float, p))) + "\n" for p in points),
                encoding="utf-8",
            )
    if args.sources:
        if args.timestep is None or args.steps is None:
            raise SystemExit("the sources need the time step and the number of steps")
        media = [int(digit) for digit in args.sources]
        write_sources(
            work / "sources.fsrm", args.mesh, media, args.timestep, args.steps
        )
        overrides += ["SourceType.Type=50", "SourceType.FileName='sources.fsrm'"]

    # what the run was computed from, so that a snapshot comparison can tell a
    # change of the inputs from a change of the numerics. The absolute mesh
    # path is left out, since it differs between machines; the mesh is
    # identified by its own content hash instead.
    inputs = {
        "parameters": hashlib.sha256(
            (case_dir / args.parameters).read_bytes()
        ).hexdigest(),
        "overrides": overrides,
        "files": {
            Path(name).name: hashlib.sha256((case_dir / name).read_bytes()).hexdigest()
            for name in files
        },
        "timestep": args.timestep,
        "steps": args.steps,
    }
    if args.restart is not None:
        inputs["restart"] = {"steps": args.restart, "overrides": restart_overrides}
    result["inputs-id"] = hashlib.sha256(
        json.dumps(inputs, sort_keys=True).encode("utf-8")
    ).hexdigest()[:16]
    if args.mesh_manifest:
        manifest = json.loads(Path(args.mesh_manifest).read_text(encoding="utf-8"))
        result["mesh-id"] = manifest["mesh-id"]

    if args.generate_mesh:
        if not args.mesh_manifest:
            raise SystemExit(
                "--generate-mesh needs the manifest of the mesh to generate"
            )
        generate_mesh(parameters, manifest["spec"])
    else:
        # an absolute mesh path keeps the working directory free of copies
        parameters.set("MeshNml", "MeshFile", f"'{Path(args.mesh).resolve()}'")
    # the contiguous distribution from the file order is the only decomposition
    # that is reproducible across rank counts and partitioner versions
    parameters.set("MeshNml", "PartitioningLib", "'none'")
    if args.mesh_manifest and "placement" in manifest:
        # what the run has to do to the vertices of the file (see Spec.scaling
        # in minimesh.py)
        placement = manifest["placement"]
        rows = [placement["displacement"], *placement["scaling"]]
        keys = ("displacement", "scalingmatrixx", "scalingmatrixy", "scalingmatrixz")
        for key, row in zip(keys, rows):
            parameters.set("MeshNml", key, f"'{' '.join(repr(v) for v in row)}'")
    if args.timestep is not None:
        # FixTimeStep caps the step; below the CFL limit of every cell it is
        # the step, which makes runs comparable across meshes, materials and
        # orders. check_log confirms from the log that the cap is the active
        # constraint. A power of two keeps N * dt, EndTime / dt and the
        # accumulated time exact, so SeisSol computes exactly N steps of
        # exactly dt: with a decimal width, the step count ceil(EndTime / dt)
        # comes out as N + 1 for about one N in fourteen.
        mantissa, _ = math.frexp(args.timestep)
        if args.timestep <= 0 or mantissa != 0.5:
            raise SystemExit(
                f"the time step {args.timestep!r} is not a power of two; "
                f"use e.g. {2.0 ** round(math.log2(abs(args.timestep) or 1.0))!r}"
            )
        if args.lts:
            # the cells step as their CFL limit lets them, in clusters at the
            # rate 2, which SeisSol's default of FixTimeStep leaves alone; the
            # time step samples the volume receivers, and with the steps, the
            # end time
            parameters.set("Discretization", "ClusteredLTS", "2")
            parameters.set("Discretization", "FixTimeStep", "5000.0")
            if capabilities["order"] >= 7:
                # the CFL number of the cases, 0.5, is beyond what these orders
                # are stable with (0.3 to 0.4, by the mesh), and a wave blows up
                # within some hundred steps; without LTS, the time step of the
                # cases lies below that, or they are over before it shows
                parameters.set("Discretization", "CFL", "0.25")
        else:
            parameters.set("Discretization", "FixTimeStep", repr(args.timestep))
        # one receiver sample per time step, at exactly its times
        parameters.set("Output", "pickdt", repr(args.timestep))
        if args.steps is not None:
            parameters.set("AbortCriteria", "EndTime", repr(args.steps * args.timestep))
    apply_overrides(parameters, overrides)
    if args.mesh_manifest and "rotation" in manifest:
        turn_case(work, parameters, manifest["rotation"])
    if args.ring:
        import ring

        exact = ring.read_ring(work / parameters.get("equations", "MaterialFileName"))
        (work / "inicondition-ring.yaml").write_text(
            exact.initial_state(), encoding="utf-8"
        )

    prefix = parameters.get("Output", "OutputFile") or "output/out"
    (work / Path(prefix).parent).mkdir(parents=True, exist_ok=True)

    # A case with a restart runs up to the restart first, which writes a
    # checkpoint at its end; the run of the case restarts from it, with the
    # overrides of the restart on top of those of the case.
    if args.restart is not None:
        if args.timestep is None or args.steps is None:
            raise SystemExit("a restart needs the time step and the number of steps")
        if not 0 < args.restart < args.steps:
            raise SystemExit(
                f"the restart at step {args.restart} does not lie within the "
                f"{args.steps} steps of the case"
            )
        restart_time = repr(args.restart * args.timestep)
        before = ParameterFile(parameters.render())
        before.set("AbortCriteria", "EndTime", restart_time)
        before.set("Output", "checkpoint", "1")
        before.set("Output", "checkpointinterval", restart_time)
        (work / "parameters-before-restart.par").write_text(
            before.render(), encoding="utf-8"
        )
        parameters.set("Output", "checkpoint", "0")
        apply_overrides(parameters, restart_overrides)
    (work / "parameters.par").write_text(parameters.render(), encoding="utf-8")

    launch = []
    if args.ranks > 1:
        if not args.mpiexec:
            raise SystemExit(
                "more than one rank requested but no launcher was configured"
            )
        launch += [args.mpiexec, args.numproc_flag, str(args.ranks)]
        launch += args.mpiexec_flags
    else:
        launch += args.launcher
    command = launch + [args.binary, "parameters.par"]

    environment = dict(os.environ)
    # the run computes in the configuration the case and its snapshot key describe: the one named,
    # or else the first one of the executable, which a configuration chosen in the environment
    # would replace
    if args.seissol_configuration:
        environment["SEISSOL_CONFIGURATION"] = args.seissol_configuration
    else:
        environment.pop("SEISSOL_CONFIGURATION", None)
    environment["OMP_NUM_THREADS"] = str(args.threads)
    # A run of several ranks advances its communication in a thread of its own, on a CPU that no
    # OpenMP worker of the node holds, and SeisSol does not start without one: its OpenMP threads are
    # bound for that. Whether one is left where the ranks and their threads take every CPU there is
    # depends on how the MPI library and the OpenMP runtime bind them (on the CI's runners of four,
    # only the build with GCC found one), so there the run polls instead, as the CI's runs of
    # verify.py do; the environment can say otherwise. With the places of cores, a thread holds all
    # CPUs of its core: the CI's runners have two cores of two CPUs each, which two ranks of one
    # thread take completely.
    # A run of one rank has no communication thread, and its threads stay unbound: bound, every such
    # run would take the first core, to whose place the OpenMP runtimes bind the initial thread, and
    # the runs that CTest starts side by side would all share that core, while the others idle.
    if args.ranks > 1:
        environment.setdefault("OMP_PLACES", "cores")
        environment.setdefault("OMP_PROC_BIND", "close")
        if environment["OMP_PLACES"] == "cores":
            units, unit = available_cores(), "cores"
        else:
            units, unit = available_cpus(), "CPUs"
        if (
            units <= args.ranks * args.threads
            and "SEISSOL_COMMTHREAD" not in environment
        ):
            environment["SEISSOL_COMMTHREAD"] = "0"
            print(
                f"communication by polling: {args.ranks} ranks of {args.threads} threads on "
                f"{units} {unit} leave none for a communication thread"
            )
    # Mini SeisSol times the ranks of a run on several, for node weights of the partitioning, which
    # the mini meshes do without (PartitioningLib 'none' keeps the cells where they were read); in
    # a build without optimization, as the one measuring the coverage, it takes minutes
    environment["SEISSOL_MINISEISSOL"] = "0"
    # what the case sets in the environment of its run, e.g. a scheduling of its own
    for entry in args.env:
        name, _, value = entry.partition("=")
        environment[name] = value

    restart_arguments = []
    if args.restart is not None:
        before_command = launch + [args.binary, "parameters-before-restart.par"]
        print("running up to the restart:", " ".join(before_command), flush=True)
        before_returncode, _ = run_ranks(
            before_command,
            work / "seissol-before-restart.log",
            args.ranks,
            cwd=work,
            env=environment,
        )
        # the checkpoints are counted from the one at the start of the run on
        directory = work / Path(prefix).parent
        checkpoints = sorted(
            directory.glob(f"{Path(prefix).name}-checkpoint-*.h5"),
            key=lambda path: int(path.stem.rpartition("-")[2]),
        )
        if before_returncode != 0 or not checkpoints:
            result["status"] = "run"
            result["problems"] = [
                f"the run up to the restart failed with exit code {before_returncode} "
                f"or wrote no checkpoint (see seissol-before-restart.log)"
            ]
            record(args.result, result)
            print(f"error: {result['problems'][0]}", file=sys.stderr)
            return 1
        checkpoint = checkpoints[-1].relative_to(work)
        restart_arguments = ["-c", str(checkpoint)]
        command = launch + [args.binary] + restart_arguments + ["parameters.par"]

    # the check of the run, which has to pass wherever the run is meant to; on one process, as it
    # runs without MPI
    check_problems = []
    if args.expect_failure is None:
        check_command = args.launcher + [
            args.binary,
            "--check=check.json",
            *restart_arguments,
            "parameters.par",
        ]
        check_returncode, _ = run_logged(
            check_command, work / "check.log", cwd=work, env=environment
        )
        report_path = work / "check.json"
        report = (
            json.loads(report_path.read_text(encoding="utf-8"))
            if report_path.exists()
            else {}
        )
        if check_returncode != 0 or report.get("status") != "passed":
            check_problems.append(
                f"the check of the run failed with exit code {check_returncode} "
                f"(see check.log): {report.get('problems', [])}"
            )
        elif not report.get("mesh", {}).get("cells"):
            check_problems.append(
                "the check of the run did not find the cells of the mesh"
            )

    files_before = files_below(work / Path(prefix).parent)
    print("running:", " ".join(command), flush=True)
    returncode, output = run_ranks(
        command, work / "seissol.log", args.ranks, cwd=work, env=environment
    )
    # the lines as Python reads text: on Windows, they end in \r\n, which the
    # patterns below, anchored at the end of a line, would not match
    log = output.decode("utf-8", errors="replace").replace("\r\n", "\n")
    sys.stdout.write(log)

    result["status"] = "run"
    result["command"] = command
    result["returncode"] = returncode
    problems = []
    reports = sanitizer_reports(log)
    if (
        returncode == THREAD_SANITIZER_EXIT_CODE
        and SANITIZER_REPORT.search(log)
        and not reports
        and "SeisSol done. Goodbye." in log
    ):
        # nothing but reports that do not count: the run itself has ended well
        returncode = 0
    if reports:
        problems.append(
            f"{len(reports)} sanitizer report(s), the first: {reports[0].strip()}"
        )
    if args.expect_failure is not None:
        # a configuration that SeisSol refuses on purpose has to be refused
        # cleanly, with the reason in the log, rather than crash or run
        if returncode == 0:
            problems.append("the run succeeded, but a refusal was expected")
        elif re.search(args.expect_failure, log) is None:
            problems.append(
                f"the run failed with exit code {returncode}, but the "
                f"log does not contain {args.expect_failure!r}"
            )
        result["problems"] = problems
        record(args.result, result)
        for problem in problems:
            print(f"error: {problem}", file=sys.stderr)
        return 1 if problems else 0
    problems += check_problems
    if returncode != 0:
        problems.append(f"exit code {returncode}")
    else:
        problems += check_log(log, args.timestep, args.lts, args.lts_speedup)
        # (before the files that this script adds)
        problems += check_files(work, prefix, files_before)
        problems += write_receivers_from_hdf5(
            work / Path(prefix).parent, Path(prefix).name
        )
        problems += check_outputs(
            work,
            prefix,
            args.require_finite,
            args.activity,
            args.expect_zero,
            simulation_count(parameters, capabilities),
            args.at_most,
            capabilities["precision"] == "single",
        )
        problems += check_summary(work, prefix, args.expect_summary)
        problems += [
            f"the log does not contain {pattern!r}"
            for pattern in args.expect_log
            if re.search(pattern, log) is None
        ]
        problems += check_quantities(work, prefix, args.expect_quantities)

    if not problems and args.thresholds:
        key = "{}/o{}/{}".format(
            capabilities["equations"], capabilities["order"], capabilities["precision"]
        )
        # fused simulations carry the wave in phases of their own, and the largest error among
        # them is not the one of a single simulation
        if capabilities["fused"] > 1:
            key += "/s{}".format(capabilities["fused"])
        if args.thresholds_by == "case":
            key = f"{args.name}/{key}"
        elif args.thresholds_by == "mesh":
            key = f"{manifest['name']}/{key}"
        analysis_problems, observed = check_analysis(
            work, prefix, args.thresholds, key, args.record, capabilities["equations"]
        )
        problems += analysis_problems
        result["analysis"] = observed
        result["configuration"] = key

    result["problems"] = problems
    record(args.result, result)
    for problem in problems:
        print(f"error: {problem}", file=sys.stderr)
    return 1 if problems else 0


def _command_compare(args):
    """Compare two runs, propagating a skip when either of them was skipped."""
    result = {
        "name": args.name,
        "reference": args.reference,
        "candidate": args.candidate,
    }

    inputs = {}
    for role, path in (
        ("reference", args.reference_result),
        ("candidate", args.candidate_result),
    ):
        if path is None or not Path(path).exists():
            result["status"] = "skipped"
            result["reason"] = [f"the {role} run left no result behind"]
            record(args.result, result)
            print(f"skipped: the {role} run did not report")
            return SKIP_RETURN_CODE
        inputs[role] = json.loads(Path(path).read_text(encoding="utf-8"))

    skipped = [role for role, payload in inputs.items() if payload["status"] != "run"]
    if skipped:
        # a comparison whose inputs this build cannot produce is not a failure
        reason = [f"the {role} run was skipped" for role in skipped]
        result["status"] = "skipped"
        result["reason"] = reason
        record(args.result, result)
        print("skipped: " + "; ".join(reason))
        return SKIP_RETURN_CODE

    kinds = RECEIVER_KINDS[args.receivers]
    if (
        args.tolerance_single is not None
        and inputs["candidate"].get("capabilities", {}).get("precision") == "single"
    ):
        args.tolerance = args.tolerance_single
    if args.simulations:
        problems, worst = compare_simulations(
            Path(args.reference),
            Path(args.candidate),
            args.prefix,
            args.simulations,
            args.tolerance,
            args.floor,
            kinds,
        )
        result["simulations"] = [list(pair) for pair in args.simulations]
    else:
        problems, worst = compare_receivers(
            Path(args.reference),
            Path(args.candidate),
            args.prefix,
            args.tolerance,
            args.floor,
            kinds,
            negate=frozenset(args.negate),
            scale=args.scale,
            until=args.until,
            restarted=args.restarted,
            columns=args.column,
            decay=args.decay,
        )
    if args.energies is not None:
        energy_problems, energy_worst = compare_energies(
            Path(args.reference), Path(args.candidate), args.prefix, args.energies
        )
        problems += energy_problems
        worst.update(energy_worst)
    result["receivers"] = args.receivers
    result["status"] = "run"
    result["tolerance"] = args.tolerance
    result["worst-relative"] = worst
    result["problems"] = problems
    record(args.result, result)
    for problem in problems:
        print(f"error: {problem}", file=sys.stderr)
    return 1 if problems else 0


# --------------------------------------------------------------------------
# snapshots
# --------------------------------------------------------------------------


def _fingerprint_receiver(path):
    """Condense a receiver file into what a later run can be held against.

    The hash says whether anything changed at all; the statistics say by how
    much, and stay comparable across compilers, where the hash cannot. The
    norm is summed with fsum, which is exact and independent of order.
    """
    names, rows = read_receiver(path)
    count = len(rows)
    entry = {
        "sha256": hashlib.sha256(output_bytes(path)).hexdigest(),
        "samples": count,
        "end-time": rows[-1][0] if rows else None,
        "columns": {},
    }
    for column in range(1, len(rows[0]) if rows else 0):
        name = names[column] if column < len(names) else str(column)
        if name in entry["columns"]:
            name = f"{name}#{column}"
        values = [row[column] for row in rows]
        entry["columns"][name] = {
            "l2": math.sqrt(math.fsum(value * value for value in values)),
            "max": max(abs(value) for value in values),
            "final": values[-1],
            "quarters": [values[(k * (count - 1)) // 4] for k in (1, 2, 3)],
        }
    return entry


def _fingerprint_analysis(path):
    norms = read_analysis(path)
    return {
        "sha256": hashlib.sha256(output_bytes(path)).hexdigest(),
        "norms": {
            f"{norm}/{variable}": value
            for norm, values in norms.items()
            for variable, value in values.items()
        },
    }


def fingerprint(work, prefix):
    """Numbers that stand for the outputs of a run, per file of receivers and of the
    analysis, to compare with a snapshot."""
    directory = work / Path(prefix).parent
    name = Path(prefix).name
    outputs = {}
    for kind in ("receiver", "faultreceiver"):
        for path in sorted(directory.glob(f"{name}-{kind}-*.dat")):
            outputs[path.name] = _fingerprint_receiver(path)
    analysis = directory / f"{name}-analysis.csv"
    if analysis.exists():
        outputs[analysis.name] = _fingerprint_analysis(analysis)
    return outputs


def _relative(a, b, scale):
    if a == b:
        return 0.0
    return abs(a - b) / scale if scale > 0 else math.inf


# receiver columns that are components of one vector or tensor
_COMPONENTS = {
    **{name: "stress" for name in ("s_xx", "s_yy", "s_zz", "s_xy", "s_yz", "s_xz")},
    **{name: "velocity" for name in ("v1", "v2", "v3")},
    # the filtration velocity of a poroelastic material
    **{name: "fluid velocity" for name in ("v1_f", "v2_f", "v3_f")},
    **{name: "traction" for name in ("T_s", "T_d", "P_n")},
    **{name: "initial traction" for name in ("Ts0", "Td0", "Pn0")},
    **{name: "slip" for name in ("Sls", "Sld")},
    **{name: "slip rate" for name in ("SRs", "SRd")},
}


def _component_group(column):
    """The vector or tensor a receiver column is a component of, per simulation.

    A column that is no component is a group of its own.
    """
    name, bracket, simulation = column.partition("[")
    group = _COMPONENTS.get(name)
    return group + bracket + simulation if group else column


def compare_fingerprints(reference, current):
    """Compare two sets of fingerprints.

    Differences are measured relative to the amplitude of the signal they
    belong to, the column's maximum over time, so that a value near a zero
    crossing of a large signal does not count as a large relative change. The
    components of a vector or a tensor share that amplitude, the largest among
    them: a component the run leaves at zero, like the dip slip of a pure
    strike slip, holds rounding noise only, and against its own amplitude any
    other rounding would look like a change of order one.
    Returns the structural problems, the largest deviation per quantity, and
    the files that are identical to the byte.
    """
    problems = []
    worst = {}
    identical = []
    for name in sorted(set(reference) - set(current)):
        problems.append(f"{name} is in the reference but was not written")
    for name in sorted(set(current) - set(reference)):
        problems.append(f"{name} was written but is not in the reference")

    for name in sorted(set(reference) & set(current)):
        old, new = reference[name], current[name]
        if old["sha256"] == new["sha256"]:
            identical.append(name)
            continue
        if "norms" in old:
            for norm in sorted(set(old["norms"]) | set(new["norms"])):
                if norm not in old["norms"] or norm not in new["norms"]:
                    problems.append(f"{name}: {norm} is only in one of the two")
                    continue
                a, b = old["norms"][norm], new["norms"][norm]
                label = f"analysis {norm.split('/')[0]}"
                deviation = _relative(a, b, max(abs(a), abs(b)))
                worst[label] = max(worst.get(label, 0.0), deviation)
            continue
        if (old["samples"], old["end-time"]) != (new["samples"], new["end-time"]):
            problems.append(
                f"{name}: {new['samples']} samples up to t = {new['end-time']}, "
                f"the reference has {old['samples']} up to t = {old['end-time']}"
            )
            continue
        common = set(old["columns"]) & set(new["columns"])
        amplitude, energy = {}, {}
        for column in common:
            group = _component_group(column)
            for stats in (old["columns"][column], new["columns"][column]):
                amplitude[group] = max(amplitude.get(group, 0.0), stats["max"])
                energy[group] = max(energy.get(group, 0.0), stats["l2"])
        for column in sorted(set(old["columns"]) | set(new["columns"])):
            if column not in common:
                problems.append(f"{name}: column {column} is only in one of the two")
                continue
            a, b = old["columns"][column], new["columns"][column]
            group = _component_group(column)
            scale = amplitude[group]
            deviations = [_relative(a["l2"], b["l2"], energy[group])]
            deviations += [_relative(a[key], b[key], scale) for key in ("max", "final")]
            deviations += [
                _relative(x, y, scale) for x, y in zip(a["quarters"], b["quarters"])
            ]
            worst[column] = max(worst.get(column, 0.0), max(deviations))
    return problems, worst, identical


def source_revision(source_dir, ignore):
    """The commit of the source tree, marked dirty for uncommitted changes.

    Changes below ``ignore`` do not count: updating references writes there,
    and would otherwise mark every reference after the first as dirty.
    """
    if not source_dir:
        return "unknown"
    try:
        commit = subprocess.run(
            ["git", "-C", source_dir, "rev-parse", "--short=12", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
        pathspec = ["--", "."]
        relative = os.path.relpath(ignore, source_dir)
        if not relative.startswith(".."):
            pathspec.append(f":(exclude){relative}")
        status = subprocess.run(
            ["git", "-C", source_dir, "status", "--porcelain", "--untracked-files=no"]
            + pathspec,
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"
    return commit + ("+dirty" if status else "")


def _describe(worst, limit=6):
    ranked = sorted(worst.items(), key=lambda item: -item[1])[:limit]
    return ", ".join(f"{name} {value:.3g}" for name, value in ranked)


def _command_snapshot(args):
    """Hold a run against its stored reference, or store it as the reference."""
    update = args.update or bool(os.environ.get("SEISSOL_UPDATE_SNAPSHOTS"))
    capabilities = json.loads(Path(args.capabilities).read_text(encoding="utf-8"))
    environment = json.loads(Path(args.environment).read_text(encoding="utf-8"))
    key = args.key.format(**{k: str(v) for k, v in capabilities.items()})
    reference_path = Path(args.reference_dir) / args.name / f"{key}.json"
    result = {"name": f"snapshot-{args.name}", "configuration": key}

    case_path = Path(args.case_result)
    if not case_path.exists():
        result["status"] = "skipped"
        result["reason"] = ["the case left no result behind"]
        record(args.result, result)
        print("skipped: the case did not report")
        return SKIP_RETURN_CODE
    if args.only_configurations and args.configuration not in args.only_configurations:
        # references are kept for a small set of configurations, so that one
        # build refreshes all of them after a deliberate change of the numerics
        result["status"] = "skipped"
        result["reason"] = [f"{args.configuration} keeps no snapshot references"]
        record(args.result, result)
        print(f"skipped: {args.configuration} keeps no snapshot references")
        return SKIP_RETURN_CODE
    case = json.loads(case_path.read_text(encoding="utf-8"))
    if case["status"] != "run":
        result["status"] = "skipped"
        result["reason"] = [f"the case was skipped: {'; '.join(case['reason'])}"]
        record(args.result, result)
        print(result["reason"][0])
        return SKIP_RETURN_CODE
    if case.get("problems"):
        # a failed run is not a snapshot of anything, and never a reference
        print(
            "error: the case itself failed; there is nothing to compare",
            file=sys.stderr,
        )
        return 1

    environment["commit"] = source_revision(args.source_dir, args.reference_dir)
    current = {
        "case": args.name,
        "configuration": key,
        "mesh-id": case.get("mesh-id"),
        "inputs-id": case.get("inputs-id"),
        "environment": environment,
        "outputs": fingerprint(Path(args.work), args.prefix),
    }

    reference = None
    if reference_path.exists():
        reference = json.loads(reference_path.read_text(encoding="utf-8"))

    if update:
        if reference is None:
            print(f"new reference {reference_path}")
        else:
            problems, worst, identical = compare_fingerprints(
                reference["outputs"], current["outputs"]
            )
            changed = [
                field.split("-")[0]
                for field in ("mesh-id", "inputs-id")
                if reference.get(field) != current[field]
            ]
            if not problems and not worst and not changed:
                print(f"reference unchanged: {reference_path}")
                return 0
            print(f"replacing reference {reference_path}")
            print(f"  it was computed at {reference['environment'].get('commit')}")
            if changed:
                print(f"  the {' and '.join(changed)} changed since")
            for problem in problems:
                print(f"  {problem}")
            if worst:
                print(f"  largest deviations accepted: {_describe(worst)}")
        reference_path.parent.mkdir(parents=True, exist_ok=True)
        reference_path.write_text(
            json.dumps(current, indent=1, sort_keys=True) + "\n", encoding="utf-8"
        )
        return 0

    if reference is None:
        result["status"] = "skipped"
        result["reason"] = [f"no reference for configuration {key}"]
        record(args.result, result)
        print(
            f"skipped: no reference for configuration {key}; to create it, run "
            "with SEISSOL_UPDATE_SNAPSHOTS=1 and commit the result deliberately"
        )
        return SKIP_RETURN_CODE

    result["status"] = "run"
    problems = []
    # a reference computed from other inputs cannot say anything about the
    # numerics; this is reported as what it is instead of as a deviation
    if reference.get("mesh-id") != current["mesh-id"]:
        problems.append(
            f"the mesh changed (reference {reference.get('mesh-id')}, now "
            f"{current['mesh-id']}); the reference is stale and has to be "
            "regenerated deliberately"
        )
    if reference.get("inputs-id") != current["inputs-id"]:
        problems.append(
            "the parameters, case files, step width or step count changed since "
            "the reference was computed; it is stale and has to be regenerated "
            "deliberately"
        )
    if problems:
        result["problems"] = problems
        record(args.result, result)
        for problem in problems:
            print(f"error: {problem}", file=sys.stderr)
        return 1

    structure, worst, identical = compare_fingerprints(
        reference["outputs"], current["outputs"]
    )
    tolerance = (
        args.tolerance_single
        if capabilities.get("precision") == "single"
        else args.tolerance_double
    )
    problems += structure
    exceeded = {name: value for name, value in worst.items() if value > tolerance}
    if exceeded:
        problems.append(
            f"deviation from the reference above the tolerance {tolerance:.3g}: "
            + _describe(exceeded)
        )

    reference_environment = dict(reference.get("environment", {}))
    reference_environment.pop("commit", None)
    here = dict(environment)
    here.pop("commit", None)
    if exceeded and reference_environment != here:
        differences = sorted(
            key
            for key in set(reference_environment) | set(here)
            if reference_environment.get(key) != here.get(key)
        )
        problems.append(
            "the reference comes from another environment ("
            + ", ".join(
                f"{key}: {reference_environment.get(key)} -> {here.get(key)}"
                for key in differences
            )
            + "); bit identity cannot be expected there, and the tolerance for "
            "this environment is to be set from the deviation measured here"
        )

    total = len(current["outputs"])
    if len(identical) == total and not structure:
        print(f"identical to the reference in all {total} outputs")
    elif not problems:
        print(
            f"{len(identical)} of {total} outputs identical, the rest within "
            f"tolerance: {_describe(worst)}"
        )
    result["worst"] = worst
    result["identical"] = len(identical)
    result["problems"] = problems
    record(args.result, result)
    for problem in problems:
        print(f"error: {problem}", file=sys.stderr)
    return 1 if problems else 0


# --------------------------------------------------------------------------
# exact solutions
# --------------------------------------------------------------------------


def _mirrored_along_y(spec):
    """Whether the mesh of the spec `spec` (minimesh.Spec, as its manifest
    holds it) is the half y > 0 of a period of twice its length along y,
    mirrored at y = 0: it ends in free surfaces at y = 0 and at its far end
    (see minimesh.py, fault2d-surface)."""
    planes = {}
    for plane, tag in spec["boundary"]:
        planes.update(
            {name: tag for name in ("ymin", "ymax")} if plane == "all" else {plane: tag}
        )
    origin = spec["origin"] or [-0.5 * length for length in spec["size"]]
    return (
        not spec["periodic"][1]
        and planes.get("ymin") == planes.get("ymax") == 1
        and origin[1] == 0.0
    )


def _crossed(spec):
    """Whether the mesh of the spec `spec` holds the faults x = 0 and y = 0, which
    cross in the middle of a square that is periodic along all axes (see
    minimesh.py, fault2d-cross)."""
    return (
        [list(plane) for plane in spec["faults"]] == [["x", None], ["y", None]]
        and all(spec["periodic"])
        and spec["size"][0] == spec["size"][1]
        and not spec["group_splits"]
    )


def _fault1d_groups(manifest):
    """The material groups at x < 0 and those at x > 0 of a fault1d mesh, which
    may be periodic across the fault as well, and mirrored along y (see
    _mirrored_along_y), or hold a second fault (see _crossed); of a ring whose
    layers meet at a fault, those of the inner and those of the outer one."""
    spec = manifest["spec"]
    if spec["cylinder"]:
        planes = [spec["faults"], spec["group_splits"]]
        if [[list(plane) for plane in kind] for kind in planes] != [[["z", None]]] * 2:
            raise SystemExit(f"{manifest['name']}: the layers do not meet at the fault")
        return (spec["group_base"],), (spec["group_base"] + 1,)
    origin = spec["origin"] or [-0.5 * length for length in spec["size"]]
    if _crossed(spec) and spec["origin"] is None:
        return (spec["group_base"],), (spec["group_base"],)
    if (
        [list(plane) for plane in spec["faults"]] != [["x", None]]
        or not (spec["periodic"][1] or _mirrored_along_y(spec))
        or not spec["periodic"][2]
        or origin[0] != -0.5 * spec["size"][0]
        or origin[2] != -0.5 * spec["size"][2]
    ):
        raise SystemExit(
            f"{manifest['name']} is no fault1d mesh: the exact solution needs the fault "
            "x = 0 in the middle of a column that is periodic along y and z"
        )
    splits = [list(plane) for plane in spec["group_splits"]]
    base = spec["group_base"]
    if not splits:
        return (base,), (base,)
    if splits == [["x", None]]:
        return (base,), (base + 1,)
    if len(splits) == 1 and splits[0][0] in ("y", "z"):
        # at right angles to the fault, both groups lie on either side of it
        return (base, base + 1), (base, base + 1)
    raise SystemExit(f"{manifest['name']}: the groups split in more than one plane")


def _uniform_group(materials, groups):
    """A group that stands for all of `groups`, which hold the same medium in the
    constant maps `materials` (see fault1d.read_constant_maps)."""
    media = [
        {**materials.get(None, {}), **materials.get(group, {})} for group in groups
    ]
    if any(medium != media[0] for medium in media):
        raise SystemExit("the medium varies along the fault, which is not uniform then")
    return groups[0]


def equations_of(parameters, capabilities, groups):
    """The equations and the number of relaxation mechanisms that the cells of the
    mesh groups `groups` compute in, which have to be the same in all of them:
    those of the configuration of the run (`capabilities`), or where the
    parameter file puts a group into another one (ConfigMap), those that its
    name states."""
    names = {}
    for entry in (parameters.get("equations", "ConfigMap") or "").split(";"):
        listed, _, name = entry.strip("'\" ").partition(":")
        names.update({group.strip(): name.strip() for group in listed.split(",")})
    found = set()
    for group in groups:
        name = names.get(str(group))
        if name is None:
            mechanisms = int(capabilities.get("mechanisms", 0))
            found.add((capabilities["equations"], mechanisms))
            continue
        parts = re.match(r"([a-z]+)(?:-m(\d+))?-o\d", name)
        if parts is None:
            raise SystemExit(f"{name} is no name of a configuration")
        found.add((parts.group(1), int(parts.group(2) or 0)))
    if len(found) != 1:
        raise SystemExit("the medium varies along the fault, which is not uniform then")
    return found.pop()


def attenuation_of(parameters, mechanisms):
    """The band of the parameters that so many anelastic mechanisms are fitted
    to, as fault1d.medium_of takes it; None without mechanisms."""
    if mechanisms == 0:
        return None
    return (
        float(parameters.get("equations", "FreqCentral")),
        float(parameters.get("equations", "FreqRatio")),
        mechanisms,
    )


def _larger(first, second):
    """The larger of two deviations, NaN where either is NaN: NaN compares
    false with everything, so that max() keeps it only where it comes first,
    and a deviation that could not be computed would pass for none."""
    if math.isnan(first) or math.isnan(second):
        return math.nan
    return max(first, second)


def _largest(values):
    """The largest of the deviations `values`, NaN where any of them is (see
    _larger); there has to be one."""
    values = list(values)
    if not values:
        raise ValueError("there is no deviation to take the largest of")
    largest = values[0]
    for value in values[1:]:
        largest = _larger(largest, value)
    return largest


def _deviation(measured, exact, scale=None):
    """The largest deviation, relative to the amplitude of the exact signal."""
    if scale is None:
        scale = max(abs(value) for value in exact)
    largest = _largest(abs(a - b) for a, b in zip(measured, exact))
    return largest / scale if scale > 0.0 else largest


def _event_deviation(measured, exact):
    """The deviation of the time of an event; an event that happened in only
    one of the two is infinitely far off, one that happened in neither is not."""
    if exact is None:
        return 0.0 if measured == 0.0 else math.inf
    if measured == 0.0 and exact > 0.0:
        return math.inf
    return abs(measured - exact) / exact if exact > 0.0 else abs(measured)


def _gauss_point_deviations(column, exact, events, law, imposed, keep=None):
    """The deviations of what a fault receiver takes from the Gauss point of
    the fault nearest to it, from the exact solution there, per quantity.

    `column` gives a column of the receiver by its name, `exact` the series
    of the exact solution at its samples and `events` the times of the
    events, of the rupture and of the dynamic stress, and the initial
    temperature with thermal pressurization. The traction, which the
    receiver computes from the velocities at its position and the friction
    coefficient and the initial stress of the Gauss point, is compared as a
    magnitude, and as that of the Godunov state, i.e. of the welded fault,
    for an imposed slip rate, so that the change the imposed slip causes
    elsewhere stays visible; with thermal pressurization, P_f is the pore
    pressure as a stress, negative where it pushes the faces apart (as
    tp_iniPressure is given). The traction and the friction coefficient are
    compared at the samples that `keep` marks, all by default.
    """

    def magnitude(first, second):
        return [math.hypot(a, b) for a, b in zip(column(first), column(second))]

    def kept(values):
        if keep is None:
            return list(values)
        return [value for value, chosen in zip(values, keep) if chosen]

    found = {}
    traction_scale = max(abs(value) for value in exact["traction"])
    reported = exact["locked-traction"] if imposed else exact["traction"]
    found["traction"] = _deviation(
        kept(magnitude("Ts0", "Td0")), kept(reported), traction_scale
    )
    found["slip"] = _deviation(magnitude("Sls", "Sld"), exact["slip"])
    found["accumulated-slip"] = _deviation(column("ASl"), exact["accumulated-slip"])
    found["peak-slip-rate"] = _deviation(column("PSR"), exact["peak-slip-rate"])
    found["rupture-time"] = _event_deviation(column("RT")[-1], events["rupture-time"])
    if not imposed:
        found["friction"] = _deviation(
            kept(column("Mud")),
            kept(exact["friction"]),
            max(abs(value) for value in exact["friction"]),
        )
        # defined for slip weakening, and among the rate-and-state laws for
        # the one with a weakened friction mu_w only
        if law in (2, 6, 16, 1058, 103):
            found["dynamic-stress-time"] = _event_deviation(
                column("DS")[-1], events["dynamic-stress-time"]
            )
    if "state" in exact:
        state = column("StV")
        if law in (7, 103):
            # a slip and a friction coefficient, respectively
            found["state"] = _deviation(state, exact["state"])
        else:
            # the state of aging and slip law spans orders of magnitude
            found["state"] = _largest(
                abs(math.log(a) - math.log(b)) if a > 0.0 else math.inf
                for a, b in zip(state, exact["state"])
            )
    if "pore-pressure" in exact:
        # the change, which is small against an initial pore pressure
        pore = exact["pore-pressure"]
        change = max(abs(value - pore[0]) for value in pore)
        found["pressure"] = _deviation(column("P_f"), pore, change)
        # the change, which is small against the initial temperature
        initial = events["initial-temperature"]
        found["temperature"] = _deviation(
            [value - initial for value in column("Tmp")],
            exact["temperature"] - initial,
        )
    return found


def compare_fault1d(
    problem, series, indices, fault_receivers, volume_receivers, rotation=None
):
    """The deviations of the receivers from the exact solution, per quantity.

    The fault receivers are compared as magnitudes, of the slip rate, the
    traction and the slip, and the direction of the slip separately, in the
    strike and dip of the documented fault frame; that the receivers use this
    frame is checked against the initial traction their header states. The
    volume receivers are compared component by component, as vectors of the
    velocity and the stress in global coordinates. On a mesh that the matrix
    `rotation` turned, the problem is the one before the turn, and its waves
    turn with the mesh.

    Where the receivers report something else than the physical quantity, they
    are held against what they report: with thermal pressurization, Pn0 is the
    effective normal stress, and for the quantities of the Gauss points, see
    _gauss_point_deviations.
    """
    import numpy as np

    exact = {key: value[indices] for key, value in series.items() if _is_series(value)}
    shear_exact = exact["traction"]
    # the direction of the slip, in the strike and dip of the fault receivers
    along = np.array([exact["slip-rate-y"], exact["slip-rate-z"]]).T @ problem.frame.T
    initial_traction = np.array(problem.loading(0.0)[1:])
    deviations = {}

    def worst(name, value):
        deviations[name] = _larger(deviations.get(name, 0.0), value)

    for names, rows, header in fault_receivers:

        def column(name, names=names, rows=rows):
            if name not in names:
                raise SystemExit(f"the fault receivers do not record {name}")
            index = names.index(name)
            return [row[index] for row in rows]

        def magnitude(first, second):
            return [math.hypot(a, b) for a, b in zip(column(first), column(second))]

        slip_rate = magnitude("SRs", "SRd")
        worst("slip-rate", _deviation(slip_rate, exact["slip-rate"]))
        traction_scale = max(abs(value) for value in shear_exact)
        normal = exact["effective-normal-stress"]
        normal_scale = max(max(abs(value) for value in normal), traction_scale)
        worst("normal-stress", _deviation(column("Pn0"), normal, normal_scale))
        events = {
            "rupture-time": series["rupture-time"],
            "dynamic-stress-time": series.get("dynamic-stress-time"),
        }
        if "temperature" in series:
            events["initial-temperature"] = series["temperature"][0]
        found = _gauss_point_deviations(
            column, exact, events, problem.law, problem.imposed
        )
        for name, value in found.items():
            worst(name, value)

        stated = np.array([float(header["T_s"][0]), float(header["T_d"][0])])
        expected = problem.frame @ initial_traction
        if np.linalg.norm(stated - expected) > 1e-6 * max(np.linalg.norm(stated), 1.0):
            raise SystemExit(
                f"the receivers state the initial traction {stated} in fault "
                f"coordinates, where the documented frame gives {expected}"
            )
        limit = 1e-3 * max(exact["slip-rate"])
        misalignment = 0.0
        for s, d, rate, direction in zip(
            column("SRs"), column("SRd"), exact["slip-rate"], along
        ):
            length = math.hypot(s, d)
            if rate < limit or length == 0.0:
                continue
            cosine = (s * direction[0] + d * direction[1]) / (length * rate)
            misalignment = _larger(misalignment, 1.0 - cosine)
        worst("direction", misalignment)

    step = series["time"][1] - series["time"][0]
    turn = np.eye(3) if rotation is None else np.asarray(rotation)
    # fused simulations record at the same points, and the waves in a medium that
    # relaxes take most of the time of the comparison
    waves = {}
    for position, (names, rows) in volume_receivers:
        distance = (turn.T @ np.asarray(position, dtype=float))[0]
        if distance not in waves:
            fluid = problem.radiated_fluid(series, distance)
            waves[distance] = (
                _turned_fields(problem.radiated(series, distance), turn),
                # the slip between isotropic media leaves the pore pressure alone
                fluid[1] if fluid is not None and np.any(fluid[1]) else None,
            )
        fields, pressure = waves[distance]
        found = _volume_deviations(
            names,
            rows,
            step,
            fields,
            pressure=pressure,
            # only a damaged solid needs it, which is isotropic here
            stiffness=(problem.left if distance < 0.0 else problem.right).stiffness,
        )
        for name, value in found.items():
            worst(name, value)
    return deviations


def compare_fault1d_energies(
    problem, series, energies, simulations, area, extent, rotation=None
):
    """The deviations of the energies that the energy output reports
    (docs/energy-output.rst) for the `simulations` simulations of the run from
    those of the exact solution, each relative to the largest value of its
    exact series; the largest ones of all simulations.

    On fault1d, the fault slips uniformly over its area A, and the traction
    of the waves it sends out is -H V, the radiation damping of the slip
    rate V (see fault1d.Problem), and in media that relax, -eta V - g * V;
    the energy output takes the traction of the waves, not the stress the
    fault is loaded with. The potency is A times the accumulated slip, and
    the seismic moment that times the harmonic mean of the shear moduli of
    the two sides along the slip so far, d^T Gamma d with the Christoffel
    matrix Gamma of the side (of the unrelaxed medium) and the direction d of
    the slip. The total frictional work is the integral of A V . H V over
    time, and the static frictional work A V . H u / 2 at a time, with u the
    slip by then and H V the traction of the waves. The kinetic and the
    strain energy, and the momentum, are those of the waves within the
    column, whose ends at x = `extent` they leave through; the momentum
    turns with a mesh that the matrix `rotation` turned, and its deviation
    is relative to the integral of rho |v| instead, as the momenta of the two
    sides cancel where their media are alike. The energies of a porous medium
    have names of their own. In media that relax, see _relaxing_energies.
    """
    import fault1d
    import numpy as np

    time = series["time"]
    rate = np.column_stack((series["slip-rate-y"], series["slip-rate-z"]))

    def integral(values):
        return np.concatenate(
            ([0.0], np.cumsum(0.5 * (values[1:] + values[:-1]) * np.diff(time)))
        )

    slip = np.column_stack([integral(column) for column in rate.T])
    length = np.linalg.norm(slip, axis=1)
    direction = np.where(
        length[:, None] > 0.0, slip / np.maximum(length, 1e-300)[:, None], (1.0, 0.0)
    )
    left, right = (
        np.einsum("ti,ij,tj->t", direction, medium.christoffel[1:, 1:], direction)
        for medium in (problem.left, problem.right)
    )
    potency = area * series["accumulated-slip"]
    if problem.relaxation is None:
        resisted = rate @ problem.eta_shear.T
    else:
        # the traction the waves take off the fault, by their propagator at it
        _, at_fault = problem.radiated(series, 0.0)
        resisted = -at_fault[:, [fault1d.VOIGT.index("xy"), fault1d.VOIGT.index("xz")]]
    exact = {
        "potency": potency,
        "seismic_moment": 2.0 * left * right / (left + right) * potency,
        "total_frictional_work": area * integral(np.einsum("ti,ti->t", rate, resisted)),
        "static_frictional_work": 0.5 * area * np.einsum("ti,ti->t", resisted, slip),
    }
    # of the waves on each side
    sides = (
        (problem.left, (extent[0], 0.0)),
        (problem.right, (0.0, extent[1])),
    )
    wanted = {name for medium, _ in sides for name in medium.energy_names}
    if problem.relaxation is not None:
        exact.update(
            _relaxing_energies(problem, series, energies, area, extent, rotation)
        )
    elif all((name, 0) in energies for name in wanted):
        # at the times of the output only, by Gauss-Legendre on either side
        kinetic_name, _ = problem.left.energy_names
        times = np.asarray(energies[(kinetic_name, 0)][0])

        def at(field):
            return np.column_stack(
                [np.interp(times, time, column) for column in np.atleast_2d(field.T)]
            )

        sums = {name: np.zeros(times.size) for name in wanted}
        momentum, magnitude = np.zeros((times.size, 3)), np.zeros(times.size)
        nodes, weights = np.polynomial.legendre.leggauss(96)
        for medium, (start, end) in sides:
            kinetic_name, strain_name = medium.energy_names
            for node, weight in zip(nodes, weights):
                x = 0.5 * (start + end) + 0.5 * (end - start) * node
                fields = problem.radiated(series, x)
                fields += problem.radiated_fluid(series, x) or ()
                kinetic, strain, carried, moved = medium.energies(*map(at, fields))
                scale = 0.5 * (end - start) * weight * area
                sums[kinetic_name] += scale * kinetic
                sums[strain_name] += scale * strain
                momentum += scale * carried
                magnitude += scale * moved
        exact.update({name: (times, values) for name, values in sums.items()})
        momentum = (
            momentum @ (np.eye(3) if rotation is None else np.asarray(rotation)).T
        )
        for axis, name in enumerate(("momentumX", "momentumY", "momentumZ")):
            exact[name] = (times, momentum[:, axis], float(np.max(magnitude)))
    return _energy_deviations(exact, time, energies, simulations)


def _energy_deviations(exact, time, energies, simulations):
    """The deviations of the energies that the energy output reports from the
    exact ones, the largest of all simulations: those are values at `time`, whose
    largest one the deviation is relative to, or the times, the values and what
    else it is relative to."""
    import numpy as np

    deviations = {}
    for name, simulation in itertools.product(exact, range(simulations)):
        if (name, simulation) not in energies:
            raise SystemExit(f"the energy output holds no {name}")
        values = exact[name]
        times, measured = energies[(name, simulation)]
        if isinstance(values, tuple):
            # at the times of the output it gives, which are among those of the output
            measured = np.interp(values[0], times, measured)
            expected = values[1]
            scale = values[2] if len(values) > 2 else float(np.max(np.abs(expected)))
        else:
            expected = np.interp(times, time, values)
            scale = float(np.max(np.abs(values)))
        largest = float(np.max(np.abs(np.asarray(measured) - expected)))
        key = "momentum" if name.startswith("momentum") else name.replace("_", "-")
        deviations[f"energy-{key}"] = _larger(
            deviations.get(f"energy-{key}", 0.0),
            largest / scale if scale > 0.0 else largest,
        )
    return deviations


def compare_sliding_ring(
    problem, series, indices, fault_receivers, volume_receivers, rotation
):
    """The deviations of the receivers from the exact slip along a ring (see
    ringfault.py), per quantity. The fault receivers are compared as those of a
    plane fault (see compare_fault1d), since the strike and the dip go around the
    ring with them. What the volume receivers record is relative to the largest
    value that the exact solution takes at any of them: the stress on the
    cylinders vanishes towards the surfaces of the ring, the errors do not."""
    import numpy as np

    deviations = compare_fault1d(problem, series, indices, fault_receivers, [])
    step = series["time"][1] - series["time"][0]
    # minimesh.py winds the ring around y, before it turns the mesh
    axis = np.asarray(rotation)[:, 1]
    found, largest = [], []
    for position, (names, rows) in volume_receivers:
        point = np.asarray(position, dtype=float)
        outwards = point - (point @ axis) * axis
        radius = np.linalg.norm(outwards)
        outwards /= radius
        fields = _turned_fields(
            problem.radiated(series, radius - problem.relaxation.radius),
            np.column_stack((outwards, np.cross(axis, outwards), axis)),
        )
        medium = problem.left if radius < problem.relaxation.radius else problem.right
        found.append(
            # only a damaged solid needs the stiffness, which is isotropic here
            _volume_deviations(names, rows, step, fields, stiffness=medium.stiffness)
        )
        largest.append([np.linalg.norm(field, axis=1).max() for field in fields[:2]])
    for name, scales in zip(("velocity", "stress"), np.transpose(largest)):
        for each, scale in zip(found, scales):
            deviations[name] = _larger(
                deviations.get(name, 0.0), float(each[name] * scale / max(scales))
            )
    return deviations


def compare_sliding_ring_energies(problem, series, energies, simulations):
    """The deviations of the energies that the energy output reports from those of
    the exact slip along a ring (see ringfault.SlidingRing.energies), as
    compare_fault1d_energies gives them. The slip pushes the two layers along the axis
    with opposite forces, and turns them around it: the momentum of the ring stays zero.
    """
    import numpy as np

    exact, magnitude = problem.energies(series)
    time = series["time"]
    for name in ("momentumX", "momentumY", "momentumZ"):
        exact[name] = (time, np.zeros(time.size), float(np.max(magnitude)))
    return _energy_deviations(exact, time, energies, simulations)


def _relaxing_energies(problem, series, energies, area, extent, rotation):
    """The energies of the energy output within the column, of media whose
    shear wave relaxes (see fault1d.Relaxation), at the times of the output
    until the first front reaches an end of the column: the outflow planes
    absorb the unrelaxed wave, and reflect what has relaxed (see
    minimesh.py), which the column then holds as well. By Gauss-Legendre on
    either side, from the fields of fault1d.Problem.relaxing_fields, as
    docs/energy-output.rst defines the energies:

    * an anelastic medium stores 2 mu_r eps^2 in its relaxed stiffness, mu_r
      = mu_U (1 - sum_l Y_l), and 2 mu_U Y_l e_l^2 in the spring of each
      mechanism l, whose dashpot dissipates 4 omega_l mu_U Y_l e_l^2, with
      the tensor components eps and e_l of the shear strains, summed over
      xy and xz;
    * a porous medium moves the kinetic energy
      (rho_bar v^2 + 2 rho_f v . w + m w^2) / 2 with the velocity w of the
      fluid relative to the skeleton, stores sigma^2 / (2 mu) of its shear
      stress, the pressure staying zero, and Darcy's friction dissipates
      nu / kappa w^2;
    * plasticity without a yield stores sigma^2 / (2 mu), as an elastic
      medium on the other side of the fault does, and turns the stress into
      the plastic strain at the rate sigma / (2 mu T_v), whose eta grows at
      its magnitude: the plastic moment is the integral of mu eta.

    The momentum is rho v, of a porous medium rho_bar v + rho_f w."""
    import fault1d
    import numpy as np

    kinetic_names = [medium.energy_names[0] for medium in (problem.left, problem.right)]
    if any((name, 0) not in energies for name in kinetic_names):
        return {}
    output = np.asarray(energies[(kinetic_names[0], 0)][0])
    leave = min(
        abs(extent[0]) / problem.left.shear_speed,
        abs(extent[1]) / problem.right.shear_speed,
    )
    times = output[output <= leave]
    time = series["time"]
    # the fields up to the last of these times, a step on
    kept = int(np.searchsorted(time, times[-1])) + 2
    reduced = {
        name: values[:kept] if np.ndim(values) and len(values) == len(time) else values
        for name, values in series.items()
    }
    fine = reduced["time"]
    sums = {}
    momentum, magnitude = np.zeros((times.size, 3)), np.zeros(times.size)

    def add(name, values):
        sums[name] = sums.get(name, 0.0) + values

    nodes, weights = np.polynomial.legendre.leggauss(96)
    for start, end in ((extent[0], 0.0), (0.0, extent[1])):
        medium = problem.left if end <= 0.0 else problem.right
        dispersion = medium.dispersion
        kinetic_name, strain_name = medium.energy_names
        mu = medium.stiffness[3, 3]
        for node, weight in zip(nodes, weights):
            x = 0.5 * (start + end) + 0.5 * (end - start) * node
            fields = problem.relaxing_fields(reduced, x)

            def at(field):
                return np.column_stack(
                    [np.interp(times, fine, column) for column in field.T]
                )

            scale = 0.5 * (end - start) * weight * area
            velocity, stress = at(fields["velocity"]), at(fields["stress"])
            if isinstance(dispersion, fault1d.Porosity):
                fluid = at(fields["fluid"])
                add(
                    kinetic_name,
                    scale
                    * 0.5
                    * np.sum(
                        dispersion.mixture * velocity**2
                        + 2.0 * dispersion.rho_fluid * velocity * fluid
                        + dispersion.inertia * fluid**2,
                        axis=1,
                    ),
                )
                add(
                    strain_name,
                    scale * np.sum(stress**2, axis=1) / (2.0 * mu),
                )
                add(
                    "darcy_dissipation_rate",
                    scale * dispersion.drag * np.sum(fluid**2, axis=1),
                )
                carried = dispersion.mixture * velocity + dispersion.rho_fluid * fluid
                moved = dispersion.mixture * np.linalg.norm(
                    velocity, axis=1
                ) + dispersion.rho_fluid * np.linalg.norm(fluid, axis=1)
            else:
                add(
                    kinetic_name,
                    scale * 0.5 * medium.rho * np.sum(velocity**2, axis=1),
                )
                carried = medium.rho * velocity
                moved = medium.rho * np.linalg.norm(velocity, axis=1)
            if isinstance(dispersion, fault1d.Anelasticity):
                relaxed = mu * (1.0 - float(np.sum(dispersion.s_coefficients)))
                strain = at(fields["strain"])
                add(
                    strain_name,
                    scale * 2.0 * relaxed * np.sum(strain**2, axis=1),
                )
                stored, dissipated = 0.0, 0.0
                for index, (omega, coefficient) in enumerate(
                    zip(dispersion.frequencies, dispersion.s_coefficients)
                ):
                    spring = np.sum(at(fields[f"spring-{index}"]) ** 2, axis=1)
                    stored = stored + 2.0 * mu * coefficient * spring
                    dissipated = dissipated + 4.0 * omega * mu * coefficient * spring
                add("anelastic_strain_energy", scale * stored)
                add("viscous_dissipation_rate", scale * dissipated)
            if dispersion is None or isinstance(dispersion, fault1d.Yieldless):
                add(
                    strain_name,
                    scale * np.sum(stress**2, axis=1) / (2.0 * mu),
                )
            if isinstance(dispersion, fault1d.Yieldless):
                rate = np.linalg.norm(fields["stress"], axis=1) * (
                    dispersion.frequency / (2.0 * mu)
                )
                eta = np.concatenate(
                    ([0.0], np.cumsum(0.5 * (rate[1:] + rate[:-1]) * np.diff(fine)))
                )
                add("plastic_moment", scale * mu * np.interp(times, fine, eta))
            momentum[:, 1:] += scale * carried
            magnitude += scale * moved
    exact = {name: (times, values) for name, values in sums.items()}
    momentum = momentum @ (np.eye(3) if rotation is None else np.asarray(rotation)).T
    for axis, name in enumerate(("momentumX", "momentumY", "momentumZ")):
        exact[name] = (times, momentum[:, axis], float(np.max(magnitude)))
    return exact


def _volume_deviations(
    names, rows, step, radiated, end=None, pressure=None, stiffness=None
):
    """The deviations of what a volume receiver records from the velocity
    and the stress of the exact solution, which `radiated` gives per step of
    its integration, as vectors in global coordinates, and from the pore
    pressure `pressure`, if given; up to the time `end`, if given. A damaged
    solid records its strain, whose stress is that of the `stiffness` (in Voigt
    notation, in the order of fault1d.VOIGT)."""
    import fault1d
    import numpy as np

    recorded = np.array(rows)
    if end is not None:
        recorded = recorded[recorded[:, names.index("Time")] <= end]
    # the volume receivers sample on their own, up to a step before the end
    position = recorded[:, names.index("Time")] / step
    samples = np.rint(position).astype(int)
    fields = list(radiated)
    if pressure is not None:
        fields.append(pressure[:, None])
    if np.all(np.abs(position - samples) <= 1e-6):
        fields = [field[samples] for field in fields]
    else:
        # stepping locally, the rupture steps at its CFL limit, and the volume
        # receivers sample between the points of the integration
        times = recorded[:, names.index("Time")]
        fields = [
            np.column_stack(
                [
                    np.interp(times, np.arange(field.shape[0]) * step, column)
                    for column in field.T
                ]
            )
            for field in fields
        ]
    velocity, stress = fields[:2]
    deviations = {}
    index = [names.index(name) for name in ("v1", "v2", "v3")]
    error = np.linalg.norm(recorded[:, index] - velocity, axis=1)
    deviations["velocity"] = float(error.max() / np.linalg.norm(velocity, axis=1).max())
    if "eps_xx" in names:
        strain = recorded[:, [names.index(f"eps_{name}") for name in fault1d.VOIGT]]
        # the receivers record the components of the tensor, half the shear
        strain[:, 3:] *= 2.0
        stresses = strain @ np.asarray(stiffness).T
    else:
        stresses = recorded[:, [names.index(f"s_{name}") for name in fault1d.VOIGT]]
    error = np.linalg.norm(stresses - stress, axis=1)
    deviations["stress"] = float(error.max() / np.linalg.norm(stress, axis=1).max())
    if pressure is not None:
        error = np.abs(recorded[:, names.index("p")] - fields[2][:, 0])
        deviations["pore-pressure"] = float(error.max() / np.abs(fields[2]).max())
    return deviations


def _turned_fields(fields, rotation):
    """The velocity and the stress (in the order of fault1d.VOIGT) of
    `fields`, per row, turned by the matrix `rotation`."""
    import fault1d
    import numpy as np

    velocity, stress = fields
    pairs = [("xyz".index(name[0]), "xyz".index(name[1])) for name in fault1d.VOIGT]
    tensor = np.zeros((stress.shape[0], 3, 3))
    for column, (i, j) in enumerate(pairs):
        tensor[:, i, j] = tensor[:, j, i] = stress[:, column]
    tensor = np.einsum("ik,tkl,jl->tij", rotation, tensor, rotation)
    turned = np.column_stack([tensor[:, i, j] for i, j in pairs])
    return velocity @ np.asarray(rotation).T, turned


def _is_series(value):
    return hasattr(value, "shape") and value.shape != ()


# what the fault receivers compute at their own position, from the jump of the
# velocity across the fault, and what the volume receivers record; the other
# quantities of the fault receivers come from the Gauss point of the fault
# nearest to them
_AT_RECEIVER = ("slip-rate", "normal-stress", "direction", "velocity", "stress")


def compare_front(front, step, fault_receivers, volume_receivers):
    """The deviations of the receivers from the exact solution of a forced
    rupture front, per quantity, as compare_fault1d takes them for the problem
    at the position of each receiver, up to the time to which it holds there
    (see fault1d.Front.window). Only the quantities of _AT_RECEIVER are
    compared: a front reaches the Gauss point next to a receiver at another
    time than the receiver."""
    import fault1d
    import numpy as np

    deviations = {}
    # by the points, which fused simulations share, and the end times
    solutions = {}

    def solve(point, rows, time):
        """The problem at the point, its solution, and the rows up to the
        time to which it holds."""
        key = (*point, rows[-1][time])
        if key not in solutions:
            problem = front.problem_at(point)
            solutions[key] = problem, problem.solve(rows[-1][time], step)
        problem, series = solutions[key]
        rate = series["slip-rate"]
        slipping = np.flatnonzero(rate > 0.0)
        # the time from the rupture time on to the first slip, before which
        # nothing leaves the fault
        onset = 0.0
        if slipping.size and slipping[0] > 0:
            onset = series["time"][slipping[0] - 1] - front.rupture_time(point)
        end = front.window(point, max(onset, 0.0))
        rows = [row for row in rows if row[time] <= end]
        held = rate[: int(np.searchsorted(series["time"], end, side="right"))]
        if len(rows) < 2 or not held.max() >= fault1d.RUPTURE_SLIP_RATE:
            raise SystemExit(
                f"the fault at {point} does not slip in the {end:.4g} s for "
                "which the exact solution holds there"
            )
        return problem, series, rows

    def merge(found):
        for name in _AT_RECEIVER:
            if name in found:
                deviations[name] = _larger(deviations.get(name, 0.0), found[name])

    for names, rows, header in fault_receivers:
        point = [float(header[name][0]) for name in ("x1", "x2", "x3")]
        if "Vr" in names:
            # the rupture velocity of the face of the receiver, from the
            # gradient of the rupture times of its Gauss points, which the
            # front sets once, at its own speed (see docs/fault-output.rst);
            # zero until it has passed all of them
            speed = rows[-1][names.index("Vr")]
            deviations["rupture-velocity"] = _larger(
                deviations.get("rupture-velocity", 0.0),
                abs(speed - front.speed) / front.speed,
            )
        problem, series, rows = solve(point, rows, 0)
        indices = [round(row[0] / step) for row in rows]
        merge(compare_fault1d(problem, series, indices, [(names, rows, header)], []))
    for position, (names, rows) in volume_receivers:
        problem, series, rows = solve(position, rows, names.index("Time"))
        merge(compare_fault1d(problem, series, [], [], [(position, (names, rows))]))
    return deviations


def _antiplane_point(solver, header):
    """The index of the point of the spectral method on which a fault
    receiver lies; between them, its Fourier series rings where the rupture
    front is sharp."""
    y = float(header["x2"][0])
    spacing = solver.length / solver.count
    point = (y - solver.y[0]) / spacing
    if abs(point - round(point)) * spacing > 1e-6:
        raise SystemExit(
            f"the fault receiver at y = {y} lies between the points of the "
            f"spectral method, which are {spacing} m apart from y = {solver.y[0]}"
        )
    return int(round(point)) % solver.count


def _on_gauss_points(mesh, capabilities, positions):
    """Whether each fault receiver at `positions` lies on a Gauss point of
    the fault of `mesh`, where what it takes from the Gauss point nearest to
    it holds at its own position. The points of a rule that is not fully
    symmetric depend on the order in which SeisSol takes the vertices of a
    face, which this does not follow; none of them counts."""
    from itertools import permutations

    import h5py
    import minimesh
    import numpy as np

    rule = capabilities.get("dr-quad-rule")
    order = capabilities.get("order")
    path = (
        Path(__file__).resolve().parents[2]
        / "codegen"
        / "matrices"
        / f"dr_{rule}_matrices_{order}.json"
    )
    if not path.exists():
        return [False] * len(positions)
    table = next(
        entry
        for entry in json.loads(path.read_text(encoding="utf-8"))
        if entry["name"] == "quadpoints"
    )
    points = np.zeros((table["rows"], table["columns"]))
    for row, column, value in table["entries"]:
        points[row - 1, column - 1] = float(value)
    barycentric = np.column_stack((1.0 - points.sum(axis=1), points))

    def canonical(values):
        return sorted(tuple(np.round(row, 12)) for row in values)

    if any(
        canonical(barycentric[:, list(order)]) != canonical(barycentric)
        for order in permutations(range(3))
    ):
        return [False] * len(positions)
    with h5py.File(mesh, "r") as handle:
        coords = handle["geometry"][:]
        connect = handle["connect"][:].astype(np.int64)
        boundary_format, _, _ = minimesh.infer_formats(handle)
        tags = minimesh.decode_boundary(handle["boundary"][:], boundary_format)
    faces = [
        coords[connect[cell, list(minimesh.FACE_VERTICES[slot])]]
        for cell, slot in zip(
            *np.nonzero(tags == minimesh.FACE_TYPES["dynamic-rupture"])
        )
    ]
    found = []
    for position in np.asarray(positions, dtype=float):
        nearest = math.inf
        for face in faces:
            size = max(
                np.linalg.norm(face[1] - face[0]), np.linalg.norm(face[2] - face[0])
            )
            nearest = min(
                nearest,
                float(np.min(np.linalg.norm(barycentric @ face - position, axis=1)))
                / size,
            )
        found.append(bool(nearest <= 1e-6))
    return found


def _first_rise(time, values):
    """The first time at which a series, or any column of an array of them,
    rises by more than a thousandth, which the friction coefficient of slip
    weakening does only where the fault heals; None where it does not. Ahead
    of a front, the friction coefficient SeisSol reports rises by a millionth
    or so, as the slip rate it accumulates, projected on the basis of the
    face (resampleSlipRate), is negative there by a little."""
    import numpy as np

    values = np.asarray(values, dtype=float)
    rises = values[1:] > values[:-1] + 1e-3 * np.abs(values[:-1])
    if values.ndim > 1:
        rises = rises.any(axis=1)
    if not rises.any():
        return None
    return float(time[1 + int(np.argmax(rises))])


def _event_time(value):
    """An event time of the spectral method, None for NaN, where the event
    does not happen."""
    return None if math.isnan(value) else float(value)


def _swapped(receiver):
    """The fault receiver `receiver` on the fault y = 0 as one on the fault x = 0,
    the mirror image of the other in the plane x = y."""
    names, rows, header = receiver
    return names, rows, {**header, "x1": header["x2"], "x2": header["x1"]}


def compare_antiplane(
    solver,
    reference,
    frame,
    fault_receivers,
    volume_receivers,
    law,
    gauss,
    crossed=False,
):
    """The deviations of the receivers from the antiplane rupture that
    antiplane.Antiplane computes, or from the in-plane rupture of
    antiplane.Inplane, as `reference` holds it at the receivers (see
    _antiplane_reference), per quantity.

    These are the quantities of _AT_RECEIVER: the slip rate, the normal
    stress and the direction of the slip that the fault receivers record,
    and the velocity and the stress of the volume receivers, as
    compare_fault1d takes them, from Antiplane.radiated; and of a fault
    receiver on a Gauss point of the fault (`gauss`, per fault receiver),
    what it takes from there, with the friction law FL=`law`, as
    _gauss_point_deviations compares it. The slip rate rises steeply where
    the rupture front arrives, so that its deviation is mostly that of the
    shape of the front, and that of the slip the one of the time it arrives.
    The slip rate that the receivers compute from the jump of the velocity
    rings, in all directions, ahead of a front that has entered their cell,
    by up to a decimetre per second, which rules out its first rise above
    fault1d.RUPTURE_SLIP_RATE as the time of the front, whereas the slip
    rate of a Gauss point is that of the friction law, which the rupture
    time takes; the direction is judged where the slip rate exceeds a tenth
    of its largest value. The fault receivers have to lie on points of the
    method along y (see _antiplane_point).

    With `crossed`, the volume receivers record the waves of two faults, x = 0
    and y = 0, which rupture alike (see _reference_field).
    """
    import numpy as np

    deviations = {}

    def worst(name, value):
        deviations[name] = _larger(deviations.get(name, 0.0), value)

    step = reference["time"][1] - reference["time"][0]
    # the column of the reference of each point of the method it holds
    points = {int(point): column for column, point in enumerate(reference["points"])}
    for (names, rows, header), on_gauss_point in zip(fault_receivers, gauss):
        point = points[_antiplane_point(solver, header)]

        def column(name, names=names, rows=rows):
            if name not in names:
                raise SystemExit(f"the fault receivers do not record {name}")
            position = names.index(name)
            return [row[position] for row in rows]

        time = column("Time")
        samples = [round(t / step) for t in time]
        rate = reference["slip-rate"][samples, point]
        shear = reference["traction"][samples, point]
        normal = reference["normal-stress"][samples, point]

        strike, dip = column("SRs"), column("SRd")
        slip_rate = [math.hypot(s, d) for s, d in zip(strike, dip)]
        # where slip weakening heals, the slip rate, the traction and the
        # friction coefficient jump; the time it heals, the first at which
        # the friction coefficient rises, is compared as an event, and those
        # three from a sample before the earlier of the two times on to a
        # sample after the later are not compared
        keep = [True] * len(time)
        if on_gauss_point and law in (2, 6, 16, 1058):
            expected = _first_rise(time, reference["friction"][samples, point])
            reported = _first_rise(time, column("Mud"))
            if expected is not None or reported is not None:
                worst("healing-time", _event_deviation(reported or 0.0, expected))
            if expected is not None and reported is not None:
                interval = time[1] - time[0]
                low = min(expected, reported) - interval
                high = max(expected, reported) + interval
                keep = [not low <= t <= high for t in time]
        worst(
            "slip-rate",
            _deviation(
                [value for value, chosen in zip(slip_rate, keep) if chosen],
                np.abs(rate)[keep],
                float(np.max(np.abs(rate))),
            ),
        )
        scale = max(float(np.max(np.abs(normal))), float(np.max(np.abs(shear))))
        worst("normal-stress", _deviation(column("Pn0"), normal, scale))
        if on_gauss_point:
            exact = {
                "traction": np.abs(shear),
                "slip": np.abs(reference["slip"][samples, point]),
            }
            for name in (
                "accumulated-slip",
                "peak-slip-rate",
                "friction",
                "state",
                "pore-pressure",
                "temperature",
            ):
                if name in reference:
                    exact[name] = reference[name][samples, point]
            if "locked-traction" in reference:
                exact["locked-traction"] = np.abs(
                    reference["locked-traction"][samples, point]
                )
            events = {
                name: _event_time(reference[name][point])
                for name in ("rupture-time", "dynamic-stress-time")
            }
            if "temperature" in reference:
                events["initial-temperature"] = reference["temperature"][0, point]
            found = _gauss_point_deviations(
                column, exact, events, law, "locked-traction" in reference, keep
            )
            for name, value in found.items():
                worst(name, value)
            expected = reference.get("rupture-velocity")
            if (
                "Vr" in names
                and expected is not None
                # a front faster than the fastest wave is where the fault
                # fails all at once, as where it nucleates; the speed of the
                # front tells nothing there, and the gradient of the rupture
                # times that SeisSol takes it from is rounding
                and expected[point] <= solver.fastest
            ):
                # the rupture velocity of the face, from the gradient of the
                # rupture times of its Gauss points at the one of the
                # receiver, once all of them have ruptured
                speed = column("Vr")[-1]
                worst(
                    "rupture-velocity",
                    abs(speed - float(expected[point])) / float(expected[point]),
                )

        # the receivers state the initial traction of the load in the fault
        # frame, before the slip rate of t = 0 takes its part of it
        stated = np.array([float(header["T_s"][0]), float(header["T_d"][0])])
        expected = frame @ (solver.direction * (shear[0] + solver.eta * rate[0]))
        if np.linalg.norm(stated - expected) > 1e-6 * max(np.linalg.norm(stated), 1.0):
            raise SystemExit(
                f"the receivers state the initial traction {stated} in fault "
                f"coordinates, where the documented frame gives {expected}"
            )
        limit = 0.1 * float(np.max(np.abs(rate)))
        misalignment = 0.0
        for s, d, length, along in zip(strike, dip, slip_rate, rate):
            if abs(along) < limit or length == 0.0:
                continue
            direction = frame @ (solver.direction * math.copysign(1.0, along))
            cosine = (s * direction[0] + d * direction[1]) / length
            misalignment = _larger(misalignment, 1.0 - cosine)
        worst("direction", misalignment)

    # the volume receivers are compared up to the time the fault first heals,
    # if it does (see _antiplane_reference)
    healed = float(reference["healed"])
    end = None if math.isnan(healed) else healed
    for position, (names, rows) in volume_receivers:
        radiated = _reference_field(reference, position, crossed)
        found = _volume_deviations(names, rows, step, radiated, end)
        for name, value in found.items():
            worst(name, value)
    return deviations


def _antiplane_reference(solver, solution, points, positions, law):
    """What compare_antiplane takes from the `solution` of the spectral
    method `solver`: its series and events at the points of the method of
    the indices `points` along y, the velocity and the stress it sends out to
    the volume receivers at `positions`, and with slip weakening (FL=`law`),
    the first time the fault heals anywhere, NaN where it does not.

    The jump of the slip rate where the fault heals runs along it faster than
    shear waves, and sends out a jump of the field, which the method resolves
    only over the time the healing takes through a cell, ahead of it as
    well; compare_antiplane compares the volume receivers up to that time."""
    import numpy as np

    reference = {"time": np.asarray(solution["time"]), "points": np.array(points)}
    for name, value in solution.items():
        value = np.asarray(value)
        if name == "time":
            continue
        if value.ndim == 2:
            reference[name] = value[:, points]
        elif value.shape == (solver.y.size,):
            reference[name] = value[points]
    if "rupture-time" in solution:
        # the speed of the front, from the slope of the rupture time along y,
        # by central differences across the period
        ruptured = np.asarray(solution["rupture-time"], dtype=float)
        spacing = solver.length / solver.count
        slope = (np.roll(ruptured, -1) - np.roll(ruptured, 1)) / (2.0 * spacing)
        with np.errstate(divide="ignore", invalid="ignore"):
            speed = np.where(np.abs(slope) > 0.0, 1.0 / np.abs(slope), np.nan)
        reference["rupture-velocity"] = speed[points]
    healed = None
    if law in (2, 6, 16, 1058):
        healed = _first_rise(solution["time"], solution["friction"])
    reference["healed"] = np.array(math.nan if healed is None else healed)
    fields = [solver.radiated(solution, x, y) for x, y, *_ in positions]
    steps = reference["time"].size
    reference["field-positions"] = np.array(
        [position[:2] for position in positions], dtype=float
    ).reshape(-1, 2)
    reference["field-velocity"] = np.array(
        [velocity for velocity, _ in fields], dtype=float
    ).reshape(-1, steps, 3)
    reference["field-stress"] = np.array(
        [stress for _, stress in fields], dtype=float
    ).reshape(-1, steps, 6)
    return reference


def _reference_field(reference, position, crossed=False):
    """The velocity and the stress that `reference` holds for the volume
    receiver at `position`. With `crossed`, they are the sum of what the fault
    x = 0 sends there, and of what its mirror image in the plane x = y does,
    the fault y = 0: that is the former at the mirror image of the receiver,
    with x and y swapped in the names of the stress components as well."""
    import fault1d
    import numpy as np

    if crossed:
        velocity, stress = _reference_field(reference, position)
        mirror = _reference_field(reference, [position[1], position[0]])
        swapped = [
            fault1d.VOIGT.index(name) for name in ("yy", "xx", "zz", "xz", "yz", "xy")
        ]
        return velocity + mirror[0], stress + mirror[1][:, swapped]
    found = np.nonzero(
        np.all(reference["field-positions"] == np.array(position[:2]), axis=1)
    )[0]
    if found.size == 0:
        raise SystemExit(f"the spectral solution holds no field at {position[:2]}")
    return reference["field-velocity"][found[0]], reference["field-stress"][found[0]]


def _reference_key(identity):
    """A key of what a spectral solution at the receivers is computed from:
    `identity`, the versions of numpy and scipy, and the scripts that compute
    it."""
    import numpy as np
    import scipy

    digest = hashlib.sha256(
        json.dumps(
            [identity, np.__version__, scipy.__version__], sort_keys=True
        ).encode()
    )
    for script in ("antiplane.py", "fault1d.py", "easimodel.py", "run_case.py"):
        digest.update(Path(__file__).with_name(script).read_bytes())
    return digest.hexdigest()[:16]


def _load_reference(path):
    """The reference that _save_reference kept at `path`."""
    import numpy as np

    with np.load(path) as data:
        return {name: data[name] for name in data.files}


def _save_reference(path, reference):
    """Keep `reference` at `path`, whole or not at all, for comparisons that
    run at the same time."""
    import numpy as np

    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(f".{path.name}.{os.getpid()}")
    with partial.open("wb") as handle:
        np.savez_compressed(handle, **reference)
    os.replace(partial, path)


def _simulations(names, rows):
    """The columns and rows of each fused simulation of a receiver that
    read_receiver joined, named as for a single simulation; the receiver
    itself without fused simulations."""
    found = sorted(
        {
            int(match.group(1))
            for match in (re.fullmatch(r".*\[(\d+)\]", name) for name in names)
            if match is not None
        }
    )
    if not found:
        return [(names, rows)]
    simulations = []
    for simulation in found:
        suffix = f"[{simulation}]"
        columns = [0] + [i for i, name in enumerate(names) if name.endswith(suffix)]
        simulations.append(
            (
                [names[0]] + [names[i][: -len(suffix)] for i in columns[1:]],
                [[row[i] for i in columns] for row in rows],
            )
        )
    return simulations


def _of_all(simulations):
    """The fault and the volume receivers of all fused simulations together: held
    against the exact solution, the worst of them counts, and what they have in
    common is computed once."""
    return (
        [receiver for faults, _ in simulations for receiver in faults],
        [receiver for _, volumes in simulations for receiver in volumes],
    )


def _worst(found):
    """The largest deviation per quantity over several comparisons."""
    deviations = {}
    for each in found:
        for name, value in each.items():
            deviations[name] = _larger(deviations.get(name, 0.0), value)
    return deviations


def _compare_antiplane_case(
    args, rupture, model, manifest, left, right, interval, simulations
):
    """compare_antiplane for a case on a mesh that is periodic across the
    fault, with the spectral method at args.points points along y, which run
    through the fault receivers, and two steps per sample: its cost grows
    with the square of the steps, and its error is mostly that of the points
    (see antiplane.py). `simulations` holds the fault and the volume
    receivers of each fused simulation; the worst of them counts.

    The spectral solution at the receivers is the same in every
    configuration that runs the case. With args.solutions, it is kept there
    under a key of all that it is computed from, the scripts included (see
    _reference_key), so that the configurations of a build compute it once,
    and a repeated comparison not at all."""
    import antiplane
    import easimodel
    import fault1d
    import numpy as np

    if left.rho != right.rho or not np.array_equal(left.stiffness, right.stiffness):
        raise fault1d.Unsupported("the spectral method takes one medium on both sides")
    if left.dispersion is not None:
        raise fault1d.Unsupported("the spectral method takes an elastic medium")
    fault_receivers = simulations[0][0]
    spec = manifest["spec"]
    width, length = spec["size"][:2]
    # a mesh that ends in free surfaces at y = 0 and at the far end of y is
    # the half y > 0 of the period of twice its length, mirrored at y = 0 (see
    # minimesh.py, fault2d-surface): an antiplane rupture about y = 0 leaves
    # no shear traction sigma_yz on either plane
    mirrored = _mirrored_along_y(spec)
    if mirrored:
        length *= 2.0
    # the points of the method run through the first fault receiver
    spacing = length / args.points
    offset = (float(fault_receivers[0][2]["x2"][0]) + 0.5 * length) % spacing
    try:
        solver = antiplane.Antiplane(left, length, width, args.points, offset)
        fault = antiplane.fault_along(easimodel.load(model), rupture, solver.y)
    except easimodel.Unsupported as reason:
        raise fault1d.Unsupported(f"{model.name}: {reason}") from reason
    if antiplane.in_plane(fault):
        if mirrored:
            # at a mirror plane, the in-plane slip leaves no normal velocity
            # rather than no normal traction
            raise fault1d.Unsupported(
                "a free surface across in-plane slip is no mirror"
            )
        solver = antiplane.Inplane(left, length, width, args.points, offset)
    # On two faults that cross, the rupture of each is the one of a single fault,
    # if both rupture alike and from the line they share: on the fault y = 0, a
    # slip along z of the fault x = 0 that is even in y leaves no traction. So,
    # the receivers on the fault y = 0 take the solution of the other one.
    crossed = _crossed(spec)
    if crossed and isinstance(solver, antiplane.Inplane):
        raise fault1d.Unsupported("faults that cross take slip along z only")
    first = [
        not crossed or abs(float(header["x1"][0])) <= 1e-6 * width
        for _, _, header in fault_receivers
    ]
    points = sorted(
        {
            _antiplane_point(solver, (receiver if on_first else _swapped(receiver))[2])
            for receiver, on_first in zip(fault_receivers, first)
        }
    )
    capabilities = json.loads(Path(args.capabilities).read_text(encoding="utf-8"))
    positions = [
        [float(header[name][0]) for name in ("x1", "x2", "x3")]
        for _, _, header in fault_receivers
    ]
    mesh = Path(args.mesh_manifest).parent / manifest["file"]
    gauss = _on_gauss_points(mesh, capabilities, positions)
    if not all(gauss):
        print(
            f"{gauss.count(False)} of the fault receivers do not lie on Gauss "
            "points of the fault of this build, whose quantities are not "
            "compared for them"
        )
    end = max(row[0] for row in fault_receivers[0][1])
    step = interval / 2
    law = int(fault[None].get("fl", 16))
    volume = [position for position, _ in simulations[0][1]]
    if crossed:
        volume = volume + [[y, x, *rest] for x, y, *rest in volume]

    path = None
    reference = None
    if args.solutions:
        # the key holds all that the solution is computed from, and nothing of
        # the case otherwise, so that cases that pose the same problem on
        # other meshes share it
        key = _reference_key(
            {
                "method": type(solver).__name__,
                "points": args.points,
                "offset": offset,
                "size": [length, width],
                "medium": [float(left.rho), np.asarray(left.stiffness).tolist()],
                "rupture": sorted(
                    (name, str(value)) for name, value in rupture.items()
                ),
                "fault": model.read_text(encoding="utf-8"),
                "end": end,
                "step": step,
                "receivers": points,
                "volume": [position[:2] for position in volume],
                "law": law,
            }
        )
        path = Path(args.solutions) / f"{type(solver).__name__.lower()}-{key}.npz"
        if path.exists():
            reference = _load_reference(path)
            print(f"the spectral solution is the one kept in {path}")
    if reference is None:
        solution = solver.solve(fault, end, step)
        reference = _antiplane_reference(solver, solution, points, volume, law)
        del solution
        if path is not None:
            _save_reference(path, reference)
            print(f"the spectral solution is kept in {path}")
    inputs = fault1d.Inputs(rupture, {})

    def on(faults, plane):
        """What there is of the list `faults` per fault receiver for those on the
        fault x = 0, with `plane` = 0, or y = 0, with `plane` = 1."""
        return [
            each for each, on_first in zip(faults, first) if on_first != bool(plane)
        ]

    found = [
        compare_antiplane(
            solver,
            reference,
            fault1d.fault_frame(inputs),
            on(faults, 0),
            volumes,
            law,
            on(gauss, 0),
            crossed,
        )
        for faults, volumes in simulations
    ]
    if crossed:
        frame = fault1d.fault_frame(inputs, axis=1)
        for faults, _ in simulations:
            swapped = [_swapped(receiver) for receiver in on(faults, 1)]
            found.append(
                compare_antiplane(
                    solver, reference, frame, swapped, [], law, on(gauss, 1)
                )
            )
    deviations = _worst(found)
    unavailable = None
    if not any(gauss):
        unavailable = (
            "no fault receiver lies on a Gauss point of the fault of this build"
        )
    return deviations, unavailable


def judge_deviations(thresholds, key, deviations, record_them, unavailable=None):
    """The problems of the deviations `deviations` of the configuration `key`
    (case/equations/o<order>/<precision>) against the table `thresholds`: a
    deviation above its threshold, one without a threshold, and a threshold
    of a deviation that was not compared, unless `unavailable` gives a reason
    why it could not be for its name. A configuration without thresholds is
    judged by none. With `record_them`, the deviations are printed in a form
    that can be pasted into the table."""
    table = json.loads(Path(thresholds).read_text(encoding="utf-8"))
    wanted = table.get("entries", {}).get(key)
    problems = []
    print(
        "deviations from the exact solution: "
        + ", ".join(f"{name}={value:.3g}" for name, value in sorted(deviations.items()))
    )
    if wanted is None:
        print(f"no thresholds for {key}")
    else:
        for name, limit in sorted(wanted.items()):
            seen = deviations.get(name)
            reason = unavailable(name) if unavailable is not None else None
            if seen is None and reason is not None:
                print(f"{name} is not compared: {reason}")
            elif seen is None:
                problems.append(f"{name} has a threshold but was not compared")
            elif limit is None:
                print(f"{key} {name} = {seen:.6g} (no threshold set)")
            elif not seen <= limit:
                problems.append(
                    f"{name} is {seen:.6g}, above the threshold {limit:.6g}"
                )
        unjudged = sorted(set(deviations) - set(wanted))
        if unjudged:
            problems.append(f"no threshold for {', '.join(unjudged)}")
    if record_them:
        print("record:", json.dumps({key: deviations}))
    return problems


def case_to_judge(args, result):
    """The record of the case that `args` names and the command judges; or
    None and the return code to end with, where there is nothing to judge: a
    skipped case skips the judgement as well, and one that failed fails it."""
    path = Path(args.case_result)
    case = json.loads(path.read_text(encoding="utf-8")) if path.exists() else None
    if case is None or case["status"] != "run":
        result["status"] = "skipped"
        result["reason"] = [
            (
                f"the case was skipped: {'; '.join(case['reason'])}"
                if case
                else "the case left no result behind"
            )
        ]
        record(args.result, result)
        print(f"skipped: {result['reason'][0]}")
        return None, SKIP_RETURN_CODE
    if case.get("problems"):
        print(
            "error: the case itself failed; there is nothing to compare",
            file=sys.stderr,
        )
        return None, 1
    return case, 0


def _command_exact(args):
    """Hold a rupture on a fault1d mesh against the exact solution of its 0D
    problem, a forced rupture front on fault2d against the one of the
    problems along it, a rupture on fault2d-periodic against the antiplane
    rupture of the spectral boundary integral method, or the slip of a fault along
    a ring against the exact one of the ring."""
    import easimodel
    import fault1d
    import ringfault

    result = {"name": f"exact-{args.name}"}
    case, returncode = case_to_judge(args, result)
    if case is None:
        return returncode

    work = Path(args.work)
    parameters = ParameterFile((work / "parameters.par").read_text(encoding="utf-8"))
    rupture = parameters.values("DynamicRupture")
    model = work / rupture["modelfilename"]
    try:
        fault = fault1d.read_constant_maps(model).get(None, {})
        uniform = None
    except fault1d.Unsupported as reason:
        # a fault that varies along it, which is held against a front
        fault, uniform = None, reason
    materials = fault1d.read_constant_maps(
        work / parameters.get("equations", "MaterialFileName")
    )
    manifest = json.loads(Path(args.mesh_manifest).read_text(encoding="utf-8"))
    # the runner turned the case with a turned mesh (see turn_case); the exact
    # solution takes it as it was before the turn, and turns what it predicts
    rotation = manifest.get("rotation")
    if rotation is not None:
        import numpy as np

        rotation = np.array(rotation)
        if fault is None:
            raise SystemExit("a turned mesh takes a uniform fault")
        fault = turned_stresses(fault, rotation.T)
        rupture = dict(rupture)
        for name, value in zip(
            ("xref", "yref", "zref"), turned_point(rupture, rotation.T)
        ):
            rupture[name] = repr(float(value))
    sides = _fault1d_groups(manifest)
    groups = [_uniform_group(materials, side) for side in sides]
    in_a_ring = bool(manifest["spec"]["cylinder"])
    # whatever the fault sends out returns to it; only the spectral method takes this
    # into account, but in a ring, whose solution holds what the surfaces send back
    returning = manifest["spec"]["periodic"][0] and not in_a_ring
    if returning and importlib.util.find_spec("scipy") is None:
        result["status"] = "skipped"
        result["reason"] = ["the spectral method needs scipy, which is not installed"]
        record(args.result, result)
        print(result["reason"][0])
        return SKIP_RETURN_CODE
    capabilities = json.loads(Path(args.capabilities).read_text(encoding="utf-8"))
    try:
        media = []
        for side, group in zip(sides, groups):
            equations, mechanisms = equations_of(parameters, capabilities, side)
            attenuation = attenuation_of(parameters, mechanisms)
            media.append(fault1d.medium_of(materials, group, attenuation, equations))
        left, right = media
        if (parameters.get("equations", "Plasticity") or "0").strip() != "0":
            # SeisSol relaxes with Tv = 0.1 where the parameters leave it out
            relaxation = float(parameters.get("equations", "Tv") or 0.1)
            plasticity = fault1d.read_constant_maps(
                work
                / (
                    parameters.get("equations", "PlasticityFileName")
                    or parameters.get("equations", "MaterialFileName")
                )
            )
            left, right = (
                fault1d.yieldless(medium, plasticity, group, relaxation)
                for medium, group in zip((left, right), groups)
            )
    except fault1d.Unsupported as reason:
        raise SystemExit(f"the case has no exact solution here: {reason}") from reason

    prefix = Path(parameters.get("Output", "OutputFile") or "output/out")
    directory = work / prefix.parent
    fault_receivers = []
    for path in sorted(directory.glob(f"{prefix.name}-faultreceiver-*.dat")):
        names, rows = read_receiver(path)
        fault_receivers.append((names, rows, read_receiver_header(path)))
    if not fault_receivers:
        raise SystemExit("the case wrote no fault receivers")
    times = [row[0] for row in fault_receivers[0][1]]
    interval = times[1] - times[0]
    stepping = parameters.get("Discretization", "ClusteredLTS") or "1"
    if (
        stepping != "1"
        and abs(times[-1] - (len(times) - 1) * interval) > 1e-9 * interval
    ):
        # stepping locally, the cluster of the rupture takes the steps of its
        # CFL limit, and a shorter one at the end, to end at the end time; the
        # sample after that one is left out
        fault_receivers = [
            (names, rows[:-1], header) for names, rows, header in fault_receivers
        ]
        times = times[:-1]
    if any(abs(t - k * interval) > 1e-9 * interval for k, t in enumerate(times)):
        raise SystemExit(
            "the fault receivers do not sample at a fixed interval from zero"
        )

    positions = [
        [float(value) for value in line.split()]
        for line in (work / parameters.get("Output", "RFileName"))
        .read_text(encoding="utf-8")
        .splitlines()
        if line.strip()
    ]
    volume_receivers = []
    for number, position in enumerate(positions, start=1):
        path = directory / f"{prefix.name}-receiver-{number:05d}.dat"
        volume_receivers.append((position, read_receiver(path)))
    # with fused simulations, each of them runs the case, and each is compared
    faults = [_simulations(names, rows) for names, rows, _ in fault_receivers]
    volumes = [_simulations(*receiver) for _, receiver in volume_receivers]
    simulations = [
        (
            [
                (*faults[i][simulation], header)
                for i, (_, _, header) in enumerate(fault_receivers)
            ],
            [
                (position, volumes[i][simulation])
                for i, (position, _) in enumerate(volume_receivers)
            ],
        )
        for simulation in range(len(faults[0]))
    ]

    # the step of the integration divides the interval of the samples, so that
    # every sample is a point of the integration
    step = interval / args.substeps
    # why the quantities of the Gauss points were not compared, if they were not
    unavailable = None
    try:
        if returning:
            deviations, unavailable = _compare_antiplane_case(
                args, rupture, model, manifest, left, right, interval, simulations
            )
        elif fault is None:
            width, length = manifest["spec"]["size"][:2]
            try:
                front = fault1d.Front(
                    rupture, easimodel.load(model), left, right, length, width
                )
            except (fault1d.Unsupported, easimodel.Unsupported) as reason:
                raise SystemExit(
                    f"{model.name} is neither uniform ({uniform}) nor a forced "
                    f"rupture front ({reason})"
                ) from reason
            deviations = compare_front(front, step, *_of_all(simulations))
        else:
            if in_a_ring:
                problem = ringfault.SlidingRing(rupture, fault, left, right)
                resolved = interval * problem.relaxation.fastest
            else:
                problem = fault1d.Problem(
                    rupture, fault, left, right, rotation=rotation
                )
                # a medium that relaxes faster than the steps resolve, as a porous
                # one does at the frequency of Biot, takes steps that resolve it
                resolved = 0.0
                if problem.relaxation is not None:
                    resolved = 4.0 * interval * float(problem.relaxation.rates.max())
            step = interval / max(args.substeps, math.ceil(resolved))
            energies = None
            if energy_file(work, prefix).exists():
                energies = read_energies(energy_file(work, prefix))
            end = max([times[-1]] + [max(t) for t, _ in (energies or {}).values()])
            series = problem.solve(math.ceil(end / step) * step, step)
            indices = [round(t / step) for t in times]
            compare = compare_sliding_ring if in_a_ring else compare_fault1d
            deviations = compare(
                problem, series, indices, *_of_all(simulations), rotation
            )
            elementwise = work / f"{prefix}-fault.xdmf"
            if elementwise.exists():
                # the triangles of the elementwise output, whose values come from the
                # degrees of freedom at the end of a step, where those of the receivers
                # come from the expansion of the step in time
                ew_times, _, attributes = read_elementwise(elementwise)
                ew_indices = [round(t / step) for t in ew_times]
                found = _worst(
                    compare_fault1d(
                        problem,
                        series,
                        ew_indices,
                        elementwise_receivers(
                            ew_times, attributes, simulation, len(simulations)
                        ),
                        [],
                        rotation,
                    )
                    for simulation in range(len(simulations))
                )
                deviations.update(
                    {f"elementwise-{name}": value for name, value in found.items()}
                )
            if energies is not None and in_a_ring:
                found = compare_sliding_ring_energies(
                    problem, series, energies, len(simulations)
                )
                deviations = _worst([deviations, found])
            elif energies is not None:
                spec = manifest["spec"]
                origin = (spec["origin"] or [-0.5 * spec["size"][0]])[0]
                extent = (origin, origin + spec["size"][0])
                area = spec["size"][1] * spec["size"][2]
                found = compare_fault1d_energies(
                    problem, series, energies, len(simulations), area, extent, rotation
                )
                deviations = _worst([deviations, found])
    except fault1d.Unsupported as reason:
        raise SystemExit(f"the case has no exact solution here: {reason}") from reason

    key = "{}/{}/o{}/{}".format(
        args.name,
        capabilities["equations"],
        capabilities["order"],
        capabilities["precision"],
    )
    problems = judge_deviations(
        args.thresholds,
        key,
        deviations,
        args.record,
        lambda name: (
            unavailable
            if unavailable is not None and name not in _AT_RECEIVER
            else None
        ),
    )

    result["status"] = "run"
    result["configuration"] = key
    result["deviations"] = deviations
    result["problems"] = problems
    record(args.result, result)
    for problem_text in problems:
        print(f"error: {problem_text}", file=sys.stderr)
    return 1 if problems else 0


class Strip:
    """A rupture that runs along y in a strip of the fault x = 0, of the fault
    model `model` (see easimodel.load) on a mesh with the spec `spec`, which is
    periodic along z, in a solid with the shear modulus `mu`. Beside the strip,
    friction holds the traction, and the fault is locked.

    Where the rupture has passed and come to rest, the slip along y does not
    change along y, and is that of a row of antiplane cracks of the width W at the
    distance P of the period (Tada, Paris and Irwin, 2000), whose traction has
    dropped by D:
        u(z) = 2 D P / (pi mu) arccosh(cos(pi z / P) / cos(pi W / (2 P))),
    with z from the middle of the strip. A rupture that runs on turns locked fault
    into this, which releases D u / 2 per area, or, on the mean over the strip,
        D^2 P^2 / (pi mu W) log(1 / cos(pi W / (2 P))).
    Of that, linear slip weakening takes (tau_s - tau_d) d_c / 2, and the waves
    take the rest. A strip that releases less cannot carry a rupture on, however
    far it has come: a rupture stops soon after it has left what started it."""

    def __init__(self, model, spec, mu):
        import easimodel

        origin = spec["origin"] or [-0.5 * length for length in spec["size"]]
        self.period = spec["size"][2]
        self.end = origin[1] + spec["size"][1]
        self.mu = mu
        count = 1024

        def along(axis, point):
            """Points along the axis, and the friction there."""
            step = spec["size"][axis] / count
            for i in range(count):
                point[axis] = origin[axis] + (i + 0.5) * step
                yield point[axis], easimodel.evaluate_at(model, point)

        # the strip is where the friction lets go of a part of the traction
        strip = [
            (z, friction)
            for z, friction in along(2, [0.0, self.end, 0.0])
            if friction["mu_d"] * abs(friction["T_n"]) < abs(friction["T_s"])
        ]
        self.width = len(strip) * self.period / count
        self.middle = 0.5 * (strip[0][0] + strip[-1][0])
        friction = strip[0][1]
        if any(other != friction for _, other in strip):
            raise SystemExit("the fault varies across the strip")
        if strip[-1][0] - strip[0][0] > self.width:
            raise SystemExit("the fault has more than one strip")
        strength = friction["mu_s"] * abs(friction["T_n"]) + friction["cohesion"]
        sliding = friction["mu_d"] * abs(friction["T_n"]) + friction["cohesion"]
        self.critical_slip = friction["d_c"]
        self.drop = abs(friction["T_s"]) - sliding
        self.fracture = 0.5 * (strength - sliding) * self.critical_slip
        # the part that fails at the start
        self.start = max(
            y
            for y, friction in along(1, [0.0, 0.0, self.middle])
            if abs(friction["T_s"])
            > friction["mu_s"] * abs(friction["T_n"]) + friction["cohesion"]
        )
        self.release = (
            (self.drop * self.period) ** 2
            / (math.pi * mu * self.width)
            * -math.log(math.cos(0.5 * math.pi * self.width / self.period))
        )

    def slip(self, z):
        """The slip that a rupture leaves behind."""
        ratio = math.cos(math.pi * (z - self.middle) / self.period) / math.cos(
            0.5 * math.pi * self.width / self.period
        )
        scale = 2.0 * self.drop * self.period / (math.pi * self.mu)
        return scale * math.acosh(max(ratio, 1.0))


def _command_strip(args):
    """Hold a rupture along a strip of a fault against the energy it has: it runs
    on and leaves the static slip behind, or it stops (see Strip)."""
    import easimodel
    import fault1d

    result = {"name": f"exact-{args.name}"}
    case, returncode = case_to_judge(args, result)
    if case is None:
        return returncode

    work = Path(args.work)
    parameters = ParameterFile((work / "parameters.par").read_text(encoding="utf-8"))
    materials = fault1d.read_constant_maps(
        work / parameters.get("equations", "MaterialFileName")
    )
    medium = {**materials.get(None, {}), **materials.get(1, {})}
    spec = json.loads(Path(args.mesh_manifest).read_text(encoding="utf-8"))["spec"]
    model = easimodel.load(work / parameters.get("DynamicRupture", "ModelFileName"))
    strip = Strip(model, spec, float(medium["mu"]))
    ratio = strip.release / strip.fracture
    print(
        f"a strip of {strip.width:g} m every {strip.period:g} m, in which a rupture that "
        f"runs on releases {ratio:.3g} times the energy it takes to weaken the fault"
    )
    if 0.8 < ratio < 1.25:
        raise SystemExit(
            "the strip is too close to the critical width for a run of this length"
        )

    prefix = Path(parameters.get("Output", "OutputFile") or "output/out")
    receivers = []
    for path in sorted(
        (work / prefix.parent).glob(f"{prefix.name}-faultreceiver-*.dat")
    ):
        names, rows = read_receiver(path)
        header = read_receiver_header(path)
        y, z = (float(header[name][0]) for name in ("x2", "x3"))
        slip, time = (rows[-1][names.index(name)] for name in ("ASl", "RT"))
        receivers.append((y, z, slip, time))
        print(
            f"y = {y:g}, z = {z:g}: slip {slip:.4g} m, static {strip.slip(z):.4g} m, "
            f"ruptured at {time:.4g} s"
        )
    # along the middle of the strip, from the part that fails at the start on
    middle = sorted(entry for entry in receivers if entry[1] == strip.middle)
    ahead = [entry for entry in middle if entry[0] > strip.start]
    problems = []
    if not any(slip > strip.critical_slip for _, _, slip, _ in middle):
        problems.append("nothing ruptured")
    deviations = {}
    if ratio > 1.0:
        times = [time for _, _, _, time in ahead]
        if not all(time > 0.0 for time in times):
            reached = max(
                (y for y, _, _, time in ahead if time > 0.0), default=strip.start
            )
            problems.append(
                f"the rupture stopped at y = {reached:g}, but has to run on"
            )
        elif times != sorted(times):
            problems.append("the rupture does not run along the strip")
        # what the start and the end of the fault change fades over the width of the
        # strip
        steady = [
            (z, slip)
            for y, z, slip, _ in receivers
            if strip.start + strip.width < y < strip.end - strip.width
        ]
        deviations["slip"] = _largest(
            abs(slip - strip.slip(z)) / strip.slip(strip.middle) for z, slip in steady
        )
    else:
        # what the start sends out carries the rupture a little further, by less than
        # twice the width of the strip
        beyond = [
            (y, slip) for y, _, slip, _ in ahead if y > strip.start + 2.0 * strip.width
        ]
        if any(slip > strip.critical_slip for _, slip in beyond):
            problems.append("the rupture ran on, but has to stop")
        deviations["slip-ahead"] = _largest(
            slip / strip.slip(strip.middle) for _, slip in beyond
        )

    capabilities = case["capabilities"]
    key = "{}/{}/o{}/{}".format(
        args.name,
        capabilities["equations"],
        capabilities["order"],
        capabilities["precision"],
    )
    problems += judge_deviations(args.thresholds, key, deviations, args.record)

    result["status"] = "run"
    result["configuration"] = key
    result["deviations"] = deviations
    result["problems"] = problems
    record(args.result, result)
    for problem in problems:
        print(f"error: {problem}", file=sys.stderr)
    return 1 if problems else 0


def plastic_relaxation(
    medium, values, pressure, relaxation, step, steps, order, driven=True
):
    """The stress, the plastic strain and its eta that a uniform state at rest
    of the Drucker-Prager material `values` gets at the end of each of `steps`
    timesteps of the length `step`, one row more than steps with the start: the
    initial stress s_xx to s_xz lies beyond the yield, and relaxes
    viscoplastically with the time `relaxation` in the `medium`
    (fault1d.Medium). The stress is the one the receivers record: without the
    initial one.

    The yield is tau_c = max(0, c cos(phi) - sigma_m sin(phi)), with
    phi = atan(bulkFriction), the cohesion c and the mean sigma_m of the
    effective stress, to which the `pressure` of a pore fluid adds, and
    tau = sqrt(J2) of the deviator s. Beyond it, the relaxation turns
    tau - tau_c down by exp(-dt / T_v) in each step, along s, and leaves the
    mean stress and the pressure. The stress it releases becomes plastic strain
    by the compliance of the medium; the norm of its growth, sqrt(e : e / 2),
    sums up to eta. As long as nothing else changes the stress, that is the
    exponential decay at the end of every step, where the volume receivers
    sample.

    In an anelastic medium, something else does. Its mechanisms take up the
    strain eps - eps_p that is not plastic,

        zeta_l' = omega_l (eps' - eps_p' - zeta_l),
        sigma' = C (eps' - eps_p') - sum_l C_l zeta_l,

    where C_l is the share Y_l of the unrelaxed stiffness C (see
    fault1d.Anelasticity): what the stress loses to the plastic strain comes
    back in part, as after any strain. The total strain eps rests. SeisSol takes
    a step without the plastic strain first, by the Taylor series of its `order`
    in time, and the plastic strain after it. With `driven` false, the
    mechanisms take up all of eps instead (equations.AttenuationStrain)."""
    import fault1d
    import numpy as np

    # the entries of a symmetric tensor as fault1d.Medium has them
    entries = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))
    unit = np.eye(3)

    def strain_of(stress):
        solved = np.linalg.solve(medium.stiffness, [stress[entry] for entry in entries])
        strain = np.zeros((3, 3))
        for (i, j), value in zip(entries, solved):
            strain[i, j] = strain[j, i] = value if i == j else 0.5 * value
        return strain

    initial = np.zeros((3, 3))
    for i, j in entries:
        name = "s_" + "xyz"[min(i, j)] + "xyz"[max(i, j)]
        initial[i, j] = initial[j, i] = float(values.get(name, 0.0))
    angle = math.atan(float(values["bulkFriction"]))
    cohesion = float(values["plastCo"])
    mechanisms = []
    if isinstance(medium.dispersion, fault1d.Anelasticity):
        modulus, mu = medium.stiffness[0, 0], medium.stiffness[5, 5]
        for omega, p, s in zip(
            medium.dispersion.frequencies,
            medium.dispersion.p_coefficients,
            medium.dispersion.s_coefficients,
        ):
            mechanisms.append((omega, modulus * p - 2.0 * mu * s, 2.0 * mu * s))

    stress, strain, eta = np.zeros((3, 3)), np.zeros((3, 3)), 0.0
    zeta = [np.zeros((3, 3)) for _ in mechanisms]
    states = [(stress, strain, eta)]
    for _ in range(steps):
        for index, (omega, bulk, shear) in enumerate(mechanisms):
            series = sum(
                (-omega) ** k * step ** (k + 1) / math.factorial(k + 1)
                for k in range(order)
            )
            integral = series * zeta[index]
            stress = stress - bulk * np.trace(integral) * unit - shear * integral
            zeta[index] = zeta[index] - omega * integral

        effective = initial + stress + pressure * unit
        mean = np.trace(effective) / 3.0
        deviator = effective - mean * unit
        tau = math.sqrt(0.5 * np.sum(deviator * deviator))
        limit = max(0.0, cohesion * math.cos(angle) - mean * math.sin(angle))
        if tau > limit:
            released = -math.expm1(-step / relaxation) * (1.0 - limit / tau) * deviator
            growth = strain_of(released)
            stress = stress - released
            strain = strain + growth
            eta += math.sqrt(0.5 * np.sum(growth * growth))
            if driven:
                zeta = [
                    of - omega * growth for of, (omega, _, _) in zip(zeta, mechanisms)
                ]
        states.append((stress, strain, eta))
    return tuple(np.array(part) for part in zip(*states))


def _matrix_exponential(matrix):
    """exp(matrix) of a small square matrix, by scaling and squaring a
    Taylor series."""
    import numpy as np

    norm = float(np.max(np.sum(np.abs(matrix), axis=1)))
    squarings = max(0, math.ceil(math.log2(norm)) + 1) if norm > 0.5 else 0
    scaled = matrix / 2.0**squarings
    result = np.eye(matrix.shape[0], dtype=complex)
    term = np.eye(matrix.shape[0], dtype=complex)
    for order in range(1, 40):
        term = term @ scaled / order
        result = result + term
        if np.max(np.abs(term)) <= 1e-18 * np.max(np.abs(result)):
            break
    for _ in range(squarings):
        result = result @ result
    return result


def _elastic_jacobians(rho, mu, lam):
    """The Jacobians A_d of q_t + sum_d A_d dq/dx_d = 0 for an isotropic
    elastic solid, in the quantities of SeisSol (s_xx, s_yy, s_zz, s_xy, s_yz,
    s_xz, v1, v2, v3; see getTransposedCoefficientMatrix of the elastic
    material)."""
    import numpy as np

    pairs = {(0, 0): 0, (1, 1): 1, (2, 2): 2, (0, 1): 3, (1, 2): 4, (0, 2): 5}
    stress = {**pairs, **{(j, i): index for (i, j), index in pairs.items()}}
    jacobians = np.zeros((3, 9, 9))
    for d in range(3):
        # d sigma_ij / dt = lam delta_ij div v + mu (dv_i/dx_j + dv_j/dx_i)
        for i in range(3):
            jacobians[d, i, 6 + d] -= lam
            if i != d:
                jacobians[d, stress[(i, d)], 6 + i] -= mu
        jacobians[d, d, 6 + d] -= 2.0 * mu
        # rho dv_i / dt = d sigma_ij / dx_j
        for i in range(3):
            jacobians[d, 6 + i, stress[(i, d)]] -= 1.0 / rho
    return jacobians


def _canonical_eigenvectors(operator):
    """The eigenvalues of `operator`, sorted by their real parts, and its
    eigenvectors as Planarwave canonicalizes them (canonicalizeEigenvectors in
    Scenarios.cpp): an eigenspace gets, one after the other, the projection of
    the coordinate axis it holds the most of (the first of equal ones), of unit
    length, its coordinate there real and positive."""
    import numpy as np

    values, vectors = np.linalg.eig(operator)
    order = np.argsort(values.real, kind="stable")
    values, vectors = values[order], vectors[:, order]
    scale = float(np.max(np.abs(values)))
    canonical = np.zeros_like(vectors, dtype=complex)
    assigned = [False] * len(values)
    for first in range(len(values)):
        if assigned[first]:
            continue
        space = [
            j
            for j in range(first, len(values))
            if not assigned[j] and abs(values[j] - values[first]) <= 1e-8 * scale
        ]
        for j in space:
            assigned[j] = True
        orthonormal, _ = np.linalg.qr(vectors[:, space])
        projector = orthonormal @ orthonormal.conj().T
        for column in space:
            largest = float(np.max(projector.diagonal().real))
            axis = 0
            while projector[axis, axis].real < (1.0 - 1e-8) * largest:
                axis += 1
            vector = projector[:, axis] / math.sqrt(projector[axis, axis].real)
            canonical[:, column] = vector
            projector = projector - np.outer(vector, vector.conj())
    return values, canonical


def plastic_wave(rho, mu, lam, kvec, relaxation, step, steps):
    """The planar wave of an elastic solid (Planarwave in Scenarios.cpp, which
    sets up its modes -S2 and P) through Drucker-Prager parameters without
    cohesion, friction and initial stress. Its yield is zero: every deviatoric
    stress relaxes towards zero with the time `relaxation` T_v, which makes
    the solid a Maxwell body in shear. The wave stays a single Fourier mode,
    the real part of q(t) exp(-i k.x), which this returns as SeisSol steps it,
    at the ends of the steps 0 to `steps` of the length `step`: each step an
    elastic one, here exact, and then the plastic correction, which turns the
    deviator down by exp(-dt / T_v). It returns as well the amplitudes of the
    plastic strain each step adds, the stress the correction releases over
    2 mu, and the amplitudes of the Maxwell body itself, without the split,
    which the split leaves by about dt / (2 T_v)."""
    import numpy as np

    kvec = np.asarray(kvec, dtype=float)
    operator = np.einsum("d,dij->ij", kvec, _elastic_jacobians(rho, mu, lam))
    _, vectors = _canonical_eigenvectors(operator)
    # the modes -S2 and P of Planarwave, at the amplitude 1 and the phase 0
    state = vectors[:, 1] + vectors[:, 8]
    deviator = np.zeros((9, 9))
    deviator[:3, :3] = np.eye(3) - 1.0 / 3.0
    deviator[3:6, 3:6] = np.eye(3)
    # q(t) exp(-i k.x) solves q_t = i (k.A) q - P q / T_v, P the deviator
    elastic = _matrix_exponential(1j * operator * step)
    released = -math.expm1(-step / relaxation)
    maxwell = _matrix_exponential((1j * operator - deviator / relaxation) * step)
    split, continuous, strains = [state], [state], []
    for _ in range(steps):
        predicted = elastic @ split[-1]
        drop = released * (deviator @ predicted)
        strains.append(drop[:6] / (2.0 * mu))
        split.append(predicted - drop)
        continuous.append(maxwell @ continuous[-1])
    return np.array(split), np.array(strains), np.array(continuous)


def _plastic_moment(strains, mu, volume, samples=2048):
    """The plastic moment mu int eta dV of the plastic strains `strains`, a
    row per step of the amplitudes of a Fourier mode, by the steps up to each
    row: eta grows by sqrt(0.5 dstrain_ij dstrain_ij) in a step, and its mean
    over a volume of whole periods is the one over the phase."""
    import numpy as np

    phases = np.exp(1j * 2.0 * np.pi * np.arange(samples) / samples)
    weights = np.array([0.5, 0.5, 0.5, 1.0, 1.0, 1.0])
    eta = np.zeros(samples)
    moments = [0.0]
    for strain in strains:
        values = (strain[:, None] * phases[None, :]).real
        eta += np.sqrt(np.einsum("c,cp->p", weights, values**2))
        moments.append(mu * volume * float(np.mean(eta)))
    return np.array(moments)


def _wave_energies(states, rho, mu, lam, volume):
    """The kinetic and the elastic strain energy of a Fourier mode with the
    amplitudes `states` (a row per time) over a volume of whole periods: the
    mean of Re(a e^(i phi)) Re(b e^(i phi)) is Re(a conj(b)) / 2."""
    import numpy as np

    velocity = states[:, 6:]
    kinetic = 0.25 * rho * volume * np.sum(np.abs(velocity) ** 2, axis=1)
    stress = states[:, :6]
    trace = stress[:, 0] + stress[:, 1] + stress[:, 2]
    deviator = stress.copy()
    deviator[:, :3] -= trace[:, None] / 3.0
    contraction = np.sum(np.abs(deviator[:, :3]) ** 2, axis=1) + 2.0 * np.sum(
        np.abs(deviator[:, 3:]) ** 2, axis=1
    )
    bulk = lam + 2.0 * mu / 3.0
    density = np.abs(trace) ** 2 / (18.0 * bulk) + contraction / (4.0 * mu)
    return kinetic, 0.5 * volume * density


def _command_damageriemann(args):
    """Hold the Riemann problems of a damaged solid along x against a solution of
    finite volumes on a fine grid (see damageriemann.py)."""
    import damageriemann
    import damagewave
    import easimodel
    import fault1d
    import numpy as np

    result = {"name": f"exact-{args.name}"}
    case_path = Path(args.case_result)
    case = (
        json.loads(case_path.read_text(encoding="utf-8"))
        if case_path.exists()
        else None
    )
    if case is None or case["status"] != "run":
        result["status"] = "skipped"
        result["reason"] = [
            "the case was skipped" if case else "the case left no result behind"
        ]
        record(args.result, result)
        print(f"skipped: {result['reason'][0]}")
        return SKIP_RETURN_CODE
    if case.get("problems"):
        print(
            "error: the case itself failed; there is nothing to compare",
            file=sys.stderr,
        )
        return 1

    work = Path(args.work)
    parameters = ParameterFile((work / "parameters.par").read_text(encoding="utf-8"))
    materials = fault1d.read_constant_maps(
        work / parameters.get("equations", "MaterialFileName")
    )
    material = dict(materials.get(None, {}))
    material.update(materials.get(1, {}))
    initial = easimodel.load(
        work / parameters.get("IniCondition", "filename").strip("'\"")
    )
    manifest = json.loads(Path(args.mesh_manifest).read_text(encoding="utf-8"))
    length = float(manifest["spec"]["size"][0])

    # the states on both sides of x = 0, which the ends of the periodic column
    # join the other way round
    sides = [easimodel.evaluate_at(initial, (x, 0.0, 0.0)) for x in (-1.0, 1.0)]
    for name in damagewave.PASSIVE + ("alpha", "breakage"):
        if float(sides[0].get(name, 0.0)) != float(sides[1].get(name, 0.0)):
            raise SystemExit(
                f"{name} has to be the same on both sides: the flux along x keeps it"
            )
    for name in damagewave.PASSIVE:
        if float(sides[0].get(name, 0.0)) != 0.0:
            raise SystemExit(
                f"the initial {name} has to be zero: the reference keeps it"
            )
    if float(sides[0].get("breakage", 0.0)) != 0.0:
        raise SystemExit("the reference holds without breakage")
    if float(material.get("Cd", 0.0)) != 0.0:
        raise SystemExit("the reference holds where the damage does not grow (Cd = 0)")
    alpha = float(sides[0].get("alpha", 0.0))
    left, right = (
        np.array([float(side.get(name, 0.0)) for name in damagewave.ACTIVE])
        for side in sides
    )
    column = damageriemann.Column(damagewave.DamagedSolid(material, alpha))

    prefix = Path(parameters.get("Output", "OutputFile") or "output/out")
    paths = sorted((work / prefix.parent).glob(f"{prefix.name}-receiver-*.dat"))
    if not paths:
        raise SystemExit("the case wrote no receivers")
    records = []
    for path in paths:
        names, rows = read_receiver(path)
        header = read_receiver_header(path)
        records.append((float(header["x1"][0]), names, np.array(rows)))
    positions = np.array([x for x, _, _ in records])
    end = max(float(rows[-1, names.index("Time")]) for _, names, rows in records)

    # the reference at the receivers, sampled at every step and taken onto
    # the times of the receivers
    cells = args.cells
    dx = length / cells
    centers = -0.5 * length + (np.arange(cells) + 0.5) * dx

    def sample(t, q):
        return t, np.stack(
            [np.interp(positions, centers, q[:, k], period=length) for k in range(6)],
            axis=-1,
        )

    samples = damageriemann.solve(
        column, left, right, length, cells, end, flux="local", order=2, sample=sample
    )
    times = np.array([t for t, _ in samples])
    values = np.array([v for _, v in samples])

    # relative to the largest jump of each kind: a wave of one family moves the
    # components of the others as well, more than a small jump of their own
    jumps = np.abs(right - left)
    scales = {"strain": float(jumps[:3].max()), "velocity": float(jumps[3:].max())}
    worst = {"strain": 0.0, "velocity": 0.0, "passive": 0.0, "alpha": 0.0}
    for index, (x, names, rows) in enumerate(records):
        recorded_times = rows[:, names.index("Time")]
        for k, name in enumerate(damagewave.ACTIVE):
            kind = "strain" if k < 3 else "velocity"
            expected = np.interp(recorded_times, times, values[:, index, k])
            for column_index in columns_of(names, name):
                deviation = float(np.mean(np.abs(rows[:, column_index] - expected)))
                worst[kind] = _larger(worst[kind], deviation / scales[kind])
        for name in damagewave.PASSIVE:
            for column_index in columns_of(names, name):
                worst["passive"] = _larger(
                    worst["passive"],
                    float(np.max(np.abs(rows[:, column_index]))) / scales["strain"],
                )
        for column_index in columns_of(names, "alpha"):
            worst["alpha"] = _larger(
                worst["alpha"], float(np.max(np.abs(rows[:, column_index] - alpha)))
            )

    capabilities = case["capabilities"]
    key = "{}/{}/o{}/{}".format(
        args.name,
        capabilities["equations"],
        capabilities["order"],
        capabilities["precision"],
    )
    problems = judge_deviations(args.thresholds, key, worst, args.record)
    result["configuration"] = key
    result["status"] = "run"
    result["deviations"] = worst
    result["problems"] = problems
    record(args.result, result)
    for problem in problems:
        print(f"error: {problem}", file=sys.stderr)
    return 1 if problems else 0


def _damage_plane_wave(work, parameters, state, length, receivers):
    """The plane wave of _command_damagewave through a uniform solid: its scales,
    its damage, and what it gives at each of the receivers `receivers`."""
    import damagewave
    import fault1d
    import numpy as np

    materials = fault1d.read_constant_maps(
        work / parameters.get("equations", "MaterialFileName")
    )
    material = dict(materials.get(None, {}))
    material.update(materials.get(1, {}))
    wavenumber = 2.0 * math.pi / length

    # the initial state is a cosine of one wavelength along x; read its amplitudes
    # where the cosine is one, and hold it there, at a quarter and at a half of the
    # wavelength to that shape
    amplitudes = state(0.0)
    strains = damagewave.ACTIVE[:3] + damagewave.PASSIVE
    scales = {
        "strain": max(abs(float(amplitudes.get(n, 0.0))) for n in strains),
        "velocity": max(
            abs(float(amplitudes.get(n, 0.0))) for n in damagewave.ACTIVE[3:]
        ),
    }
    for offset, factor in ((0.25, 0.0), (0.5, -1.0), (0.125, math.sqrt(0.5))):
        shifted = state(offset * length)
        for name in damagewave.ACTIVE + damagewave.PASSIVE:
            expected = factor * float(amplitudes.get(name, 0.0))
            scale = scales["strain" if name in strains else "velocity"]
            if abs(float(shifted.get(name, 0.0)) - expected) > 1e-12 * scale:
                raise SystemExit(
                    f"the initial {name} is not a cosine of one wavelength along x"
                )
    for name in damagewave.PASSIVE:
        if float(amplitudes.get(name, 0.0)) != 0.0:
            raise SystemExit(
                f"the initial {name} has to be zero: a wave along x keeps it"
            )
    alpha = float(amplitudes.get("alpha", 0.0))
    if float(amplitudes.get("breakage", 0.0)) != 0.0:
        raise SystemExit("the exact solution holds without breakage")
    if float(material.get("Cd", 0.0)) != 0.0:
        raise SystemExit(
            "the exact solution holds where the damage does not grow (Cd = 0)"
        )

    solid = damagewave.DamagedSolid(material, alpha)
    wave = damagewave.PlaneWave(
        solid,
        {name: float(amplitudes.get(name, 0.0)) for name in damagewave.ACTIVE},
        wavenumber,
    )
    print(
        "the speeds of the waves along x: "
        + ", ".join(f"{speed:.6g}" for speed in wave.speeds)
    )
    expected = [wave.at(np.full_like(times, x), times) for x, times in receivers]
    return scales, alpha, expected


def _damage_column(work, parameters, state, length, receivers, points):
    """The same for a solid that varies along x (see damagewave.VaryingColumn),
    from the material and the initial state at the points of a column of
    `points` points."""
    import damagewave
    import easimodel
    import numpy as np

    model = easimodel.load(
        work / parameters.get("equations", "MaterialFileName").strip("'\"")
    )
    grid = damagewave.VaryingColumn.grid(points, length)
    materials = [easimodel.evaluate_at(model, (x, 0.0, 0.0), 1) for x in grid]
    if any(material is None for material in materials):
        raise SystemExit("the material does not cover the column along x")
    starts = [state(x) for x in grid]
    strains = damagewave.ACTIVE[:3] + damagewave.PASSIVE
    scales = {
        "strain": max(abs(float(s.get(n, 0.0))) for s in starts for n in strains),
        "velocity": max(
            abs(float(s.get(n, 0.0))) for s in starts for n in damagewave.ACTIVE[3:]
        ),
    }
    for name in damagewave.PASSIVE:
        if any(float(s.get(name, 0.0)) != 0.0 for s in starts):
            raise SystemExit(
                f"the initial {name} has to be zero: a wave along x keeps it"
            )
    alphas = {float(s.get("alpha", 0.0)) for s in starts}
    if len(alphas) != 1:
        raise SystemExit("the reference holds at a damage that is the same everywhere")
    alpha = alphas.pop()
    if any(float(s.get("breakage", 0.0)) != 0.0 for s in starts):
        raise SystemExit("the reference holds without breakage")
    if any(float(material.get("Cd", 0.0)) != 0.0 for material in materials):
        raise SystemExit("the reference holds where the damage does not grow (Cd = 0)")

    try:
        column = damagewave.VaryingColumn(
            [damagewave.DamagedSolid(material, alpha) for material in materials],
            [[float(s.get(name, 0.0)) for s in starts] for name in damagewave.ACTIVE],
            length,
        )
    except ValueError as error:
        raise SystemExit(str(error)) from error

    # one run of the column through the times of all receivers
    times = np.unique(np.concatenate([sampled for _, sampled in receivers]))
    positions = np.array([x for x, _ in receivers])
    values = np.empty((len(times), len(receivers), len(damagewave.ACTIVE)))
    for index, time in enumerate(times):
        column.advance(time)
        values[index] = column.at(positions)
    expected = [
        values[np.searchsorted(times, sampled), receiver]
        for receiver, (_, sampled) in enumerate(receivers)
    ]
    return scales, alpha, expected


def _command_damagewave(args):
    """Hold a plane wave of small amplitude through a damaged solid that a uniform
    strain pre-stresses against its exact solution, the waves of the tangent of the
    stress at the pre-strain (see damagewave.py); or, with --reference column, a
    wave through a solid that varies along x against a column of that solid along
    x (damagewave.VaryingColumn)."""
    import damagewave
    import easimodel
    import numpy as np

    result = {"name": f"exact-{args.name}"}
    case_path = Path(args.case_result)
    case = (
        json.loads(case_path.read_text(encoding="utf-8"))
        if case_path.exists()
        else None
    )
    if case is None or case["status"] != "run":
        result["status"] = "skipped"
        result["reason"] = [
            "the case was skipped" if case else "the case left no result behind"
        ]
        record(args.result, result)
        print(f"skipped: {result['reason'][0]}")
        return SKIP_RETURN_CODE
    if case.get("problems"):
        print(
            "error: the case itself failed; there is nothing to compare",
            file=sys.stderr,
        )
        return 1

    work = Path(args.work)
    parameters = ParameterFile((work / "parameters.par").read_text(encoding="utf-8"))
    initial = easimodel.load(
        work / parameters.get("IniCondition", "filename").strip("'\"")
    )
    manifest = json.loads(Path(args.mesh_manifest).read_text(encoding="utf-8"))
    length = float(manifest["spec"]["size"][0])

    def state(x):
        return easimodel.evaluate_at(initial, (x, 0.0, 0.0))

    prefix = Path(parameters.get("Output", "OutputFile") or "output/out")
    paths = sorted((work / prefix.parent).glob(f"{prefix.name}-receiver-*.dat"))
    if not paths:
        raise SystemExit("the case wrote no receivers")
    receivers = []
    for path in paths:
        names, rows = read_receiver(path)
        rows = np.array(rows)
        header = read_receiver_header(path)
        receivers.append((path, names, rows, float(header["x1"][0])))
    sampled = [(x, rows[:, names.index("Time")]) for _, names, rows, x in receivers]
    if args.reference == "column":
        scales, alpha, expectations = _damage_column(
            work, parameters, state, length, sampled, args.points
        )
    else:
        scales, alpha, expectations = _damage_plane_wave(
            work, parameters, state, length, sampled
        )

    worst = {"strain": 0.0, "velocity": 0.0, "passive": 0.0, "alpha": 0.0}
    for (_, names, rows, _), expected in zip(receivers, expectations):
        for index, name in enumerate(damagewave.ACTIVE):
            kind = "strain" if index < 3 else "velocity"
            for column in columns_of(names, name):
                worst[kind] = _larger(
                    worst[kind],
                    float(np.max(np.abs(rows[:, column] - expected[:, index])))
                    / scales[kind],
                )
        for name in damagewave.PASSIVE:
            for column in columns_of(names, name):
                worst["passive"] = _larger(
                    worst["passive"],
                    float(np.max(np.abs(rows[:, column]))) / scales["strain"],
                )
        for column in columns_of(names, "alpha"):
            worst["alpha"] = _larger(
                worst["alpha"], float(np.max(np.abs(rows[:, column] - alpha)))
            )

    capabilities = case["capabilities"]
    key = "{}/{}/o{}/{}".format(
        args.name,
        capabilities["equations"],
        capabilities["order"],
        capabilities["precision"],
    )
    problems = judge_deviations(args.thresholds, key, worst, args.record)
    result["configuration"] = key
    result["status"] = "run"
    result["deviations"] = worst
    result["problems"] = problems
    record(args.result, result)
    for problem in problems:
        print(f"error: {problem}", file=sys.stderr)
    return 1 if problems else 0


def _command_plastic(args):
    """Hold a Drucker-Prager material against its exact plastic relaxation:
    a uniform state beyond the yield, in any solid (see plastic_relaxation), or
    a planar wave through the elastic material without yield (see plastic_wave),
    and with the energy output, the plastic moment, and the energies of an
    elastic solid."""
    import fault1d
    import numpy as np

    result = {"name": f"exact-{args.name}"}
    case, returncode = case_to_judge(args, result)
    if case is None:
        return returncode

    work = Path(args.work)
    parameters = ParameterFile((work / "parameters.par").read_text(encoding="utf-8"))
    name = parameters.get("equations", "PlasticityFileName") or parameters.get(
        "equations", "MaterialFileName"
    )
    maps = fault1d.read_constant_maps(work / name)
    values = dict(maps.get(None, {}))
    values.update(maps.get(1, {}))
    relaxation = float(parameters.get("equations", "Tv"))
    materials = fault1d.read_constant_maps(
        work / parameters.get("equations", "MaterialFileName")
    )
    capabilities = case["capabilities"]
    equations = capabilities["equations"]
    mechanisms = int(capabilities.get("mechanisms", 0))
    medium = fault1d.medium_of(
        materials, 1, attenuation_of(parameters, mechanisms), equations
    )
    rho = medium.rho
    # the mean shear modulus, which the plastic moment takes
    mu = float(np.mean(np.diag(medium.stiffness)[3:]))
    impedance = math.sqrt(rho * mu)
    step = float(parameters.get("Discretization", "FixTimeStep"))
    manifest = json.loads(Path(args.mesh_manifest).read_text(encoding="utf-8"))
    volume = float(np.prod(manifest["spec"]["size"]))
    prefix = Path(parameters.get("Output", "OutputFile") or "output/out")
    paths = sorted((work / prefix.parent).glob(f"{prefix.name}-receiver-*.dat"))
    if not paths:
        raise SystemExit("the case wrote no receivers")
    energies = None
    if energy_file(work, prefix).exists():
        energies = read_energies(energy_file(work, prefix))
    pairs = (
        (0, 0, "xx"),
        (1, 1, "yy"),
        (2, 2, "zz"),
        (0, 1, "xy"),
        (1, 2, "yz"),
        (0, 2, "xz"),
    )
    initial = (parameters.get("IniCondition", "cICType") or "Zero").strip("'\"")
    worst = {}

    def measured(key):
        if energies is None or (key, 0) not in energies:
            raise SystemExit(f"the energy output holds no {key}")
        times, series = energies[(key, 0)]
        return np.asarray(times), np.asarray(series)

    if initial.lower() in ("zero", "easi"):
        # a uniform state beyond the yield, in the pores under the pressure that easi gives;
        # everything holds to rounding
        pressure = 0.0
        if initial.lower() == "easi":
            state = fault1d.read_constant_maps(
                work / parameters.get("IniCondition", "filename")
            )[None]
            pressure = float(state.pop("p"))
            if any(float(value) != 0.0 for value in state.values()):
                raise SystemExit("the state has an exact solution at rest only")
        end = float(parameters.get("AbortCriteria", "EndTime"))
        strain_kind = parameters.get("equations", "AttenuationStrain") or "total"
        stress, strain, eta = plastic_relaxation(
            medium,
            values,
            pressure,
            relaxation,
            step,
            round(end / step),
            int(capabilities["order"]),
            strain_kind.strip("'\"").lower() == "elastic",
        )
        # what the plasticity releases in all
        scale = math.sqrt(0.5 * float(np.max(np.sum(stress * stress, axis=(1, 2)))))
        if scale <= 0.0:
            raise SystemExit("the initial stress does not yield")

        def at(times, series):
            return series[np.rint(np.asarray(times, dtype=float) / step).astype(int)]

        worst.update({"stress": 0.0, "velocity": 0.0})
        for path in paths:
            names, rows = read_receiver(path)
            rows = np.array(rows)
            expected = at(rows[:, names.index("Time")], stress)
            for i, j, component in pairs:
                for column in columns_of(names, f"s_{component}"):
                    recorded = rows[:, column]
                    worst["stress"] = _larger(
                        worst["stress"],
                        float(np.max(np.abs(recorded - expected[:, i, j]))) / scale,
                    )
            for component in ("v1", "v2", "v3"):
                # a uniform state stays at rest; the velocity is held against the one
                # that a shear wave would carry of the stress the relaxation releases
                for column in columns_of(names, component):
                    recorded = rows[:, column]
                    worst["velocity"] = _larger(
                        worst["velocity"],
                        float(np.max(np.abs(recorded))) * impedance / scale,
                    )
        for path in field_outputs(work, prefix, "volume"):
            times, _, fields = read_field_output(path)
            strains = {f"ep_{c}": at(times, strain)[:, i, j] for i, j, c in pairs}
            strains["eta"] = at(times, eta)
            for name, exact in strains.items():
                written = [
                    recorded
                    for field, recorded in fields.items()
                    if re.fullmatch(name + r"(-\d+)?", field)
                ]
                if not written:
                    raise SystemExit(f"{path.name} holds no {name}")
                for recorded in written:
                    deviation = np.max(np.abs(recorded - exact[:, None, None]))
                    worst["plastic-strain"] = _larger(
                        worst.get("plastic-strain", 0.0), float(deviation) / eta[-1]
                    )
        if energies is not None:
            times, moment = measured("plastic_moment")
            deviation = np.max(np.abs(moment - volume * mu * at(times, eta)))
            worst["plastic-moment"] = float(deviation) / (volume * mu * eta[-1])
            if equations in ("elastic", "anisotropic"):
                # the energy output takes the stress of the unknowns, without the initial one,
                # whose elastic strain is what the plastic strain took away
                times, stored = measured("elastic_strain_energy")
                exact = 0.5 * volume * np.sum(-stress * strain, axis=(1, 2))
                deviation = np.max(np.abs(stored - at(times, exact)))
                worst["energy-strain"] = float(deviation) / float(np.max(exact))
        tolerance = (
            args.tolerance_single
            if capabilities.get("precision") == "single"
            else args.tolerance_double
        )
        print(
            "deviations from the exact relaxation, relative to what it releases: "
            + ", ".join(f"{key}={value:.3g}" for key, value in sorted(worst.items()))
        )
        problems = [
            f"the {key} deviates by {value:.3g}, above {tolerance:.3g}"
            for key, value in sorted(worst.items())
            if not value <= tolerance
        ]
    elif initial.lower() == "planarwave":
        for key in ("plastCo", "bulkFriction") + tuple(f"s_{c}" for *_, c in pairs):
            if float(values.get(key, 0.0)) != 0.0:
                raise SystemExit(
                    "a planar wave has an exact solution here only where the "
                    f"material does not yield or always does: {key} is not zero"
                )
        kvec = [float(v) for v in parameters.get("IniCondition", "kVec").split()]
        lam = float(medium.stiffness[0, 1])
        records = []
        for path in paths:
            names, rows = read_receiver(path)
            header = read_receiver_header(path)
            point = np.array([float(header[f"x{axis}"][0]) for axis in (1, 2, 3)])
            records.append((point, names, np.array(rows)))
        end = max(float(rows[-1, names.index("Time")]) for _, names, rows in records)
        if energies is not None:
            end = max([end] + [max(times) for times, _ in energies.values()])
        steps = round(end / step)
        split, strains, continuous = plastic_wave(
            rho, mu, lam, kvec, relaxation, step, steps
        )
        scales = (
            float(np.max(np.abs(split[0, :6]))),
            float(np.max(np.abs(split[0, 6:]))),
        )
        worst.update({"stress": 0.0, "velocity": 0.0})
        unsplit = 0.0
        for point, names, rows in records:
            indices = np.rint(rows[:, names.index("Time")] / step).astype(int)
            phase = np.exp(-1j * float(np.dot(kvec, point)))
            columns = [f"s_{c}" for *_, c in pairs] + ["v1", "v2", "v3"]
            for quantity, column in enumerate(columns):
                kind, scale = (
                    ("stress", scales[0]) if quantity < 6 else ("velocity", scales[1])
                )
                expected = (split[indices, quantity] * phase).real
                for index in columns_of(names, column):
                    recorded = rows[:, index]
                    worst[kind] = _larger(
                        worst[kind], float(np.max(np.abs(recorded - expected))) / scale
                    )
                unsplit = max(
                    unsplit,
                    float(
                        np.max(
                            np.abs(
                                (
                                    continuous[indices, quantity]
                                    - split[indices, quantity]
                                )
                            )
                        )
                    )
                    / scale,
                )
        print(
            "the exact Maxwell body, without the split of the steps, lies "
            f"{unsplit:.3g} from the split"
        )
        result["unsplit"] = unsplit
        if energies is not None:
            kinetic, strain = _wave_energies(split, rho, mu, lam, volume)
            moment = _plastic_moment(strains, mu, volume)
            for key, series in (
                ("energy-kinetic", kinetic),
                ("energy-strain", strain),
                ("plastic-moment", moment),
            ):
                name = {
                    "energy-kinetic": "elastic_kinetic_energy",
                    "energy-strain": "elastic_strain_energy",
                    "plastic-moment": "plastic_moment",
                }[key]
                times, values_measured = measured(name)
                indices = np.rint(times / step).astype(int)
                worst[key] = float(
                    np.max(np.abs(values_measured - series[indices]))
                ) / float(np.max(np.abs(series)))
        key = "{}/{}/o{}/{}".format(
            args.name,
            capabilities["equations"],
            capabilities["order"],
            capabilities["precision"],
        )
        problems = judge_deviations(args.thresholds, key, worst, args.record)
        result["configuration"] = key
    else:
        raise SystemExit(
            f"no exact plastic solution for the initial condition {initial}"
        )
    result["status"] = "run"
    result["deviations"] = worst
    result["problems"] = problems
    record(args.result, result)
    for problem in problems:
        print(f"error: {problem}", file=sys.stderr)
    return 1 if problems else 0


# --------------------------------------------------------------------------
# two waves against receivers
# --------------------------------------------------------------------------


def read_polynomials(path):
    """The lists of coefficients of an easi file by the name they belong to, as
    a !PolynomialMap takes them: from the highest power down."""
    entry = re.compile(r"^\s*(\w+):\s*\[([^\]]*)\]\s*$", re.MULTILINE)
    return {
        name: [float(value) for value in values.split(",")]
        for name, values in entry.findall(Path(path).read_text(encoding="utf-8"))
    }


def _command_two_waves(args):
    """Hold the receivers of a case against the two waves along x that its
    initial state splits into where the media match, that is, have the speed c
    and the impedance Z all over: v1 = f(x - c t) + g(x + c t), and s_xx, or the
    pressure of a fluid, is Z (g - f). The state is one of polynomials in x, the
    stresses along the plane are half of s_xx, and all else is zero. Solids that
    match in the speed and the impedance of the shear waves as well carry such
    pairs in v2 and s_xy and in v3 and s_xz, where the state has them. A damaged
    solid records its strain, eps_xx = s_xx / (Z c), and half of a shear stress
    over that of the shear waves, and a damage and a breakage, which stay zero.
    What the fluid in the pores of a medium does is not compared."""
    import numpy as np

    result = {"name": f"exact-{args.name}"}
    case, returncode = case_to_judge(args, result)
    if case is None:
        return returncode

    work = Path(args.work)
    parameters = ParameterFile((work / "parameters.par").read_text(encoding="utf-8"))
    state = read_polynomials(
        work / parameters.get("IniCondition", "filename").strip("'\"")
    )
    waves = [("v1", "s_xx", args.speed, args.impedance)]
    if args.shear_speed is not None:
        waves += [
            ("v2", "s_xy", args.shear_speed, args.shear_impedance),
            ("v3", "s_xz", args.shear_speed, args.shear_impedance),
        ]

    prefix = Path(parameters.get("Output", "OutputFile"))
    paths = sorted((work / prefix.parent).glob(f"{prefix.name}-receiver-*.dat"))
    if not paths:
        raise SystemExit("the case wrote no receivers")
    zero = ("v2", "v3", "s_xy", "s_yz", "s_xz", "eps_yy", "eps_zz", "eps_xy")
    zero += ("eps_yz", "eps_xz", "alpha", "breakage")
    deviations = {}
    scales = {"v": 0.0, "s": 0.0, "e": 0.0}
    for path in paths:
        names, rows = read_receiver(path)
        rows = np.array(rows)
        x = float(read_receiver_header(path)["x1"][0])
        exact = dict.fromkeys(zero, 0.0)
        for velocity, stress, speed, impedance in waves:
            sum_of_both = np.poly1d(state[velocity])
            difference = np.poly1d(state[stress]) / impedance
            way = speed * rows[:, names.index("Time")]
            forward = ((sum_of_both - difference) / 2.0)(x - way)
            backward = ((sum_of_both + difference) / 2.0)(x + way)
            exact[velocity] = forward + backward
            exact[stress] = impedance * (backward - forward)
            strain = exact[stress] / (impedance * speed)
            exact[stress.replace("s_", "eps_")] = (
                strain if stress == "s_xx" else strain / 2.0
            )
            for kind, values in (
                ("v", exact[velocity]),
                ("s", exact[stress]),
                ("e", strain),
            ):
                scales[kind] = max(scales[kind], np.max(np.abs(values)))
        exact["s_yy"] = exact["s_zz"] = exact["s_xx"] / 2.0
        exact["pprime"] = exact["s_xx"]
        for column, name in enumerate(map(quantity_of, names)):
            if name in exact:
                deviation = np.max(np.abs(rows[:, column] - exact[name]))
                deviations[name] = _larger(deviations.get(name, 0.0), float(deviation))
    # relative to the largest of its kind, the damage and the breakage to one
    scales["p"] = scales["s"]
    deviations = {
        name: float(value / scales.get(name[0], 1.0))
        for name, value in deviations.items()
    }
    print(
        "deviations from the two waves, relative to the largest velocity, stress and strain: "
        + ", ".join(f"{name}={value:.3g}" for name, value in deviations.items())
    )
    problems = [
        f"{name} deviates by {value:.3g}, above {args.tolerance:.3g}"
        for name, value in deviations.items()
        if not value <= args.tolerance
    ]
    result["status"] = "run"
    result["deviations"] = deviations
    result["problems"] = problems
    record(args.result, result)
    for problem in problems:
        print(f"error: {problem}", file=sys.stderr)
    return 1 if problems else 0


# what the media of a run store of the energy of their waves, as the energy output names it
STORED_ENERGIES = (
    "elastic_kinetic_energy",
    "elastic_strain_energy",
    "anelastic_strain_energy",
    "acoustic_kinetic_energy",
    "acoustic_potential_energy",
    "anelastic_potential_energy",
    "poroelastic_kinetic_energy",
    "poroelastic_strain_energy",
    "damage_kinetic_energy",
    "damage_free_energy",
)


def _command_balance(args):
    """Hold the energy output of a case on a periodic mesh to the balances of its
    whole, whatever its state: the momentum stays, since the two cells of a face
    exchange what they get from each other, and the energy that the media store
    never grows, since no flux adds any. The change of the momentum is relative
    to the largest of its components, the growth of the energy, from one output
    to the next, to the energy at the start. With point sources in the cells (see
    write_sources), the momentum changes by the impulse of their forces, and by
    nothing else, and the energy is left aside, as they add some."""
    import numpy as np

    result = {"name": f"balance-{args.name}"}
    case, returncode = case_to_judge(args, result)
    if case is None:
        return returncode

    work = Path(args.work)
    parameters = ParameterFile((work / "parameters.par").read_text(encoding="utf-8"))
    prefix = Path(parameters.get("Output", "OutputFile"))
    path = energy_file(work / prefix.parent, prefix.name)
    if not path.exists():
        raise SystemExit("the case wrote no energies")
    energies = read_energies(path)
    simulations = sorted({simulation for _, simulation in energies})
    worst = {"momentum": 0.0, "growth": 0.0}
    impulse = np.zeros((len(simulations), 1, 1))
    sources = work / "sources.fsrm"
    if sources.exists():
        times = energies[("momentumX", simulations[0])][0]
        impulse = impulse_of_sources(sources, times, len(simulations))
    for simulation, given in zip(simulations, impulse):
        momentum = np.array(
            [energies[(f"momentum{axis}", simulation)][1] for axis in "XYZ"]
        )
        energy = sum(
            np.array(energies[(name, simulation)][1])
            for name in STORED_ENERGIES
            if (name, simulation) in energies
        )
        if energy.size < 2:
            raise SystemExit(f"{path.name} has the initial state only")
        scale = np.max(np.abs(momentum[:, 0]))
        if not (scale > 0.0 and energy[0] > 0.0):
            raise SystemExit("the state has no momentum or no energy to begin with")
        scale = max(scale, np.max(np.abs(given)))
        drift = float(np.max(np.abs(momentum - momentum[:, :1] - given)) / scale)
        growth = float(np.max(np.diff(energy)) / energy[0])
        if sources.exists():
            growth = 0.0
        worst["momentum"] = _larger(worst["momentum"], drift)
        worst["growth"] = _larger(worst["growth"], growth)
        print(
            f"simulation {simulation}: the momentum is off by {drift:.3g}, and "
            f"{energy[-1] / energy[0]:.4g} of the energy are left"
        )
    problems = [
        f"the {name} is {value:.3g}, above {args.tolerance:.3g}"
        for name, value in (
            ("change of the momentum", worst["momentum"]),
            ("growth of the energy", worst["growth"]),
        )
        if not value <= args.tolerance
    ]
    result["status"] = "run"
    result["deviations"] = worst
    result["problems"] = problems
    record(args.result, result)
    for problem in problems:
        print(f"error: {problem}", file=sys.stderr)
    return 1 if problems else 0


def _command_steady(args):
    """Hold the receivers of a case to the initial state, which is a steady one:
    no quantity may change by more than the tolerance, relative to the largest
    velocity, or for a stress or a pressure, to the largest one, or to what the
    impedance makes of that velocity where this is larger. The strain of a
    damaged solid takes the largest velocity over the wave speed instead, its
    damage and its breakage are compared as they are."""
    import numpy as np

    result = {"name": f"exact-{args.name}"}
    case, returncode = case_to_judge(args, result)
    if case is None:
        return returncode

    work = Path(args.work)
    parameters = ParameterFile((work / "parameters.par").read_text(encoding="utf-8"))
    prefix = Path(parameters.get("Output", "OutputFile"))
    paths = sorted((work / prefix.parent).glob(f"{prefix.name}-receiver-*.dat"))
    if not paths:
        raise SystemExit("the case wrote no receivers")

    def kind_of(name):
        if name in ("alpha", "breakage"):
            return "damage"
        if name.startswith("eps"):
            return "strain"
        return "velocity" if name.startswith("v") else "stress"

    changes = {}
    largest = {"velocity": 0.0, "stress": 0.0, "strain": 0.0}
    for path in paths:
        names, rows = read_receiver(path)
        rows = np.array(rows)
        if rows.shape[0] < 2:
            raise SystemExit(f"{path.name} has the initial state only")
        for column, name in enumerate(map(quantity_of, names)):
            if name == "Time":
                continue
            kind = kind_of(name)
            if kind in largest:
                largest[kind] = max(
                    largest[kind], float(np.max(np.abs(rows[:, column])))
                )
            change = np.max(np.abs(rows[:, column] - rows[0, column]))
            changes[name] = _larger(changes.get(name, 0.0), float(change))
    largest["stress"] = max(largest["stress"], args.impedance * largest["velocity"])
    largest["strain"] = max(largest["strain"], largest["velocity"] / args.speed)
    changes = {
        name: value / largest.get(kind_of(name), 1.0) for name, value in changes.items()
    }
    print(
        "changes of the steady state, relative to the largest velocity, stress and strain: "
        + ", ".join(f"{name}={value:.3g}" for name, value in changes.items())
    )
    problems = [
        f"{name} changes by {value:.3g}, above {args.tolerance:.3g}"
        for name, value in changes.items()
        if not value <= args.tolerance
    ]
    result["status"] = "run"
    result["deviations"] = changes
    result["problems"] = problems
    record(args.result, result)
    for problem in problems:
        print(f"error: {problem}", file=sys.stderr)
    return 1 if problems else 0


def receiver_deviations(work, prefix, fields_at):
    """The largest differences of the stresses, of the velocities and of the strains
    (which damaged cells have in place of stresses) at the volume receivers of a
    case from its exact solution, each relative to the largest one of the exact
    solution there. `fields_at` maps a point and times to the exact quantities by
    their names; others are not compared."""
    import numpy as np

    paths = sorted(work.glob(f"{prefix}-receiver-*.dat"))
    if not paths:
        raise SystemExit("the case wrote no receivers")
    largest = {"stress": 0.0, "velocity": 0.0, "strain": 0.0}
    deviations = dict(largest)
    for path in paths:
        names, rows = read_receiver(path)
        rows = np.array(rows)
        header = read_receiver_header(path)
        point = [float(header[f"x{d}"][0]) for d in (1, 2, 3)]
        fields = fields_at(point, rows[:, names.index("Time")])
        for column, name in enumerate(map(quantity_of, names)):
            if name not in fields:
                continue
            kind = {"v": "velocity", "e": "strain"}.get(name[0], "stress")
            difference = float(np.max(np.abs(rows[:, column] - fields[name])))
            deviations[kind] = _larger(deviations[kind], difference)
            largest[kind] = max(largest[kind], float(np.max(np.abs(fields[name]))))
    return {
        kind: value / largest[kind]
        for kind, value in deviations.items()
        if largest[kind] > 0.0
    }


def judge_solution(args, result, capabilities, deviations):
    """Judge the deviations of a case from its exact solution by the table of
    thresholds, by those of `args.entry` if that names another case, record them
    in `result`, and return the return code."""
    key = (
        f"{getattr(args, 'entry', None) or args.name}/{capabilities['equations']}/"
        f"o{capabilities['order']}/{capabilities['precision']}"
    )
    problems = judge_deviations(args.thresholds, key, deviations, args.record)
    result["status"] = "run"
    result["deviations"] = deviations
    result["problems"] = problems
    record(args.result, result)
    for problem in problems:
        print(f"error: {problem}", file=sys.stderr)
    return 1 if problems else 0


def _command_ring(args):
    """Hold a case on a ring of two media, which starts in the state that --ring
    writes for the run, against its exact oscillation (see ring.py): the stress and
    the velocity at the receivers, and the strain of damaged cells, relative to the
    largest of each there."""
    import ring

    result = {"name": f"exact-{args.name}"}
    case, returncode = case_to_judge(args, result)
    if case is None:
        return returncode

    work = Path(args.work)
    capabilities = json.loads(Path(args.capabilities).read_text(encoding="utf-8"))
    parameters = ParameterFile((work / "parameters.par").read_text(encoding="utf-8"))
    exact = ring.read_ring(work / parameters.get("equations", "MaterialFileName"))

    def fields_at(point, times):
        velocity, stress = exact.fields(point, times)
        fields = dict(zip(("v1", "v2", "v3"), velocity))
        tensors = {"s": stress}
        if not exact.layers[exact.side_of(point)].fluid:
            tensors["eps"] = exact.strain(point, stress)
        for tensor, values in tensors.items():
            for first, one in enumerate("xyz"):
                for second, other in enumerate("xyz"):
                    fields[f"{tensor}_{one}{other}"] = values[first, second]
        # of a fluid, which has no other stress
        return fields | {"pprime": stress[0, 0]}

    prefix = parameters.get("Output", "OutputFile")
    deviations = receiver_deviations(work, prefix, fields_at)
    return judge_solution(args, result, capabilities, deviations)


def _command_ocean(args):
    """Hold a case with the initial condition Ocean_sphere against the exact
    oscillation of the ocean (see ocean.py): the stress and the velocity at the
    receivers, relative to the largest of either there, the energies, relative
    to their sum, which stays the same, and the relative norms of the error in
    all cells at the end of the run, which SeisSol finds itself."""
    import fault1d
    import numpy as np
    import ocean

    result = {"name": f"exact-{args.name}"}
    case, returncode = case_to_judge(args, result)
    if case is None:
        return returncode

    work = Path(args.work)
    capabilities = json.loads(Path(args.capabilities).read_text(encoding="utf-8"))
    parameters = ParameterFile((work / "parameters.par").read_text(encoding="utf-8"))
    condition = parameters.values("IniCondition")
    material = fault1d.read_constant_maps(
        work / parameters.get("equations", "MaterialFileName")
    )[None]
    exact = ocean.Ocean(
        center=[float(value) for value in condition["origin"].split()],
        radius=float(condition["radius"]),
        depth=float(condition["width"]),
        density=material["rho"],
        modulus=material["lambda"],
        gravity=float(parameters.get("equations", "GravitationalAcceleration")),
        pressure=float(condition["magnitude"]),
    )

    def fields_at(point, times):
        stress = -exact.pressure(point, times)
        fields = dict.fromkeys(("s_xx", "s_yy", "s_zz", "pprime"), stress)
        fields |= dict.fromkeys(("s_xy", "s_yz", "s_xz"), 0.0 * stress)
        return fields | dict(zip(("v1", "v2", "v3"), exact.velocity(point, times)))

    prefix = parameters.get("Output", "OutputFile")
    deviations = receiver_deviations(work, prefix, fields_at)

    outputs = {
        "kinetic": "acoustic_kinetic_energy",
        "potential": "acoustic_potential_energy",
        "gravitational": "gravitational_potential_energy",
    }
    energies = read_energies(energy_file(work, prefix))
    for name, output in outputs.items():
        times, values = energies[output, 0]
        expected = exact.energies(np.array(times))
        total = sum(expected.values())
        deviations[f"energy-{name}"] = float(
            np.max(np.abs(np.array(values) - expected[name]) / total)
        )

    norms = read_analysis(
        work / f"{prefix}-analysis.csv", ANALYSIS_VELOCITIES[capabilities["equations"]]
    )
    for norm in ("L2_rel", "LInf_rel"):
        deviations[norm] = max(norms[norm].values())

    return judge_solution(args, result, capabilities, deviations)


def _command_sheared(args):
    """Hold a solid that is sheared at a constant rate in planes across which it
    varies against its exact relaxation (see sheared.py): the stress and the
    velocity at the receivers, relative to the largest of either there, and the
    energies and the momentum, which the energy output sums up over the cells."""
    import easimodel
    import fault1d
    import numpy as np
    import sheared

    result = {"name": f"exact-{args.name}"}
    case, returncode = case_to_judge(args, result)
    if case is None:
        return returncode

    work = Path(args.work)
    capabilities = json.loads(Path(args.capabilities).read_text(encoding="utf-8"))
    parameters = ParameterFile((work / "parameters.par").read_text(encoding="utf-8"))
    material = easimodel.load(work / parameters.get("equations", "MaterialFileName"))
    initial = easimodel.load(work / parameters.get("IniCondition", "filename"))
    rate = easimodel.evaluate_at(initial, (1.0, 0.0, 0.0))["v2"]
    attenuation = attenuation_of(parameters, int(capabilities.get("mechanisms", 0)))
    # an anisotropic solid takes the moduli of the isotropic one that the file has
    porous = capabilities["equations"] == "poroelastic"
    medium = "poroelastic" if porous else "elastic"

    def medium_at(z):
        values = easimodel.evaluate_at(material, (0.0, 0.0, z))
        return fault1d.medium_of({None: values}, None, attenuation, medium)

    solid = sheared.ShearedSolid(medium_at, rate)

    def fields_at(point, times):
        still = ("v1", "v3", "s_xx", "s_yy", "s_zz", "s_yz", "s_xz")
        still += ("p", "v1_f", "v2_f", "v3_f")
        fields = dict.fromkeys(still, np.zeros(times.shape))
        fields["v2"] = np.full(times.shape, rate * point[0])
        return fields | {"s_xy": solid.stress(point[2], times)}

    prefix = parameters.get("Output", "OutputFile")
    deviations = receiver_deviations(work, prefix, fields_at)

    spec = json.loads(Path(args.mesh_manifest).read_text(encoding="utf-8"))["spec"]
    origin = spec["origin"] or [-0.5 * length for length in spec["size"]]
    extent = [(start, start + size) for start, size in zip(origin, spec["size"])]
    energies = read_energies(energy_file(work, prefix))
    times = np.asarray(energies[("momentumX", 0)][0])
    simulations = sum(name == "momentumX" for name, _ in energies)
    exact = {
        name: (times, *found) for name, found in solid.energies(times, extent).items()
    }
    deviations |= _energy_deviations(exact, times, energies, simulations)
    return judge_solution(args, result, capabilities, deviations)


def _command_graded(args):
    """Hold a layer that softens towards its surfaces, and that starts to move in
    one of its modes, against its exact swing (see graded.py): the stress and the
    velocity at the receivers, relative to the largest of either there, the
    energies, and the momentum, which stays zero. Refuses files that are not
    those of the solution."""
    import easimodel
    import fault1d
    import graded
    import numpy as np

    result = {"name": f"exact-{args.name}"}
    case, returncode = case_to_judge(args, result)
    if case is None:
        return returncode

    work = Path(args.work)
    capabilities = json.loads(Path(args.capabilities).read_text(encoding="utf-8"))
    equations = capabilities["equations"]
    parameters = ParameterFile((work / "parameters.par").read_text(encoding="utf-8"))
    material = easimodel.load(work / parameters.get("equations", "MaterialFileName"))
    initial = easimodel.load(work / parameters.get("IniCondition", "filename"))
    spec = json.loads(Path(args.mesh_manifest).read_text(encoding="utf-8"))["spec"]
    height = 0.5 * spec["size"][2]
    length = height / graded.surface_of(args.order)

    values = easimodel.evaluate_at(material, (0.0, 0.0, 0.0))
    attenuation = attenuation_of(parameters, int(capabilities.get("mechanisms", 0)))
    if equations in ("acoustic", "viscoacoustic"):
        # a fluid has the modulus lambda alone, and Qp
        shear, modulus, dispersion = 0.0, values["lambda"], None
        if attenuation is not None:
            dispersion = fault1d.Anelasticity(values["Qp"], values["Qp"], *attenuation)
            modulus *= dispersion.p_factor
    else:
        # an anisotropic solid takes the moduli of the isotropic one that the file has
        porous = equations == "poroelastic"
        medium = fault1d.medium_of(
            {None: values}, None, attenuation, "poroelastic" if porous else "elastic"
        )
        shear, modulus = medium.stiffness[3, 3], medium.stiffness[0, 1]
        dispersion = medium.dispersion

    surface = easimodel.evaluate_at(initial, (0.0, 0.0, height))
    top = np.polynomial.Legendre.basis(args.order)(height / length)
    layer = graded.GradedLayer(
        values["rho"],
        shear,
        modulus,
        dispersion,
        length,
        args.order,
        surface["v1"] / top,
        surface["v3"] / top,
    )
    for z in np.linspace(-height, height, 9):
        softened = easimodel.evaluate_at(material, (0.0, 0.0, z))
        for name, value in softened.items():
            falls = name in ("mu", "lambda", "bulk_solid", "bulk_fluid")
            wanted = values[name] * (layer.modulus(z) if falls else 1.0)
            if abs(value - wanted) > 1e-10 * abs(values[name]):
                raise SystemExit(f"{name} is not the one of a graded layer at z = {z}")
        begun = easimodel.evaluate_at(initial, (0.0, 0.0, z))
        moving = layer.fields(z, np.zeros(1))
        for name in ("v1", "v3"):
            if abs(begun[name] - moving[name][0]) > 1e-10 * abs(surface[name]):
                raise SystemExit(f"{name} does not start in the mode at z = {z}")

    prefix = parameters.get("Output", "OutputFile")
    deviations = receiver_deviations(
        work, prefix, lambda point, times: layer.fields(point[2], times)
    )
    energies = read_energies(energy_file(work, prefix))
    times = np.asarray(energies[("momentumX", 0)][0])
    simulations = sum(name == "momentumX" for name, _ in energies)
    area = spec["size"][0] * spec["size"][1]
    exact = {
        name: (times, *found)
        for name, found in layer.energies(times, height, area).items()
    }
    deviations |= _energy_deviations(exact, times, energies, simulations)
    return judge_solution(args, result, capabilities, deviations)


# --------------------------------------------------------------------------
# waves with an exact solution
# --------------------------------------------------------------------------


def _acoustic_jacobians(rho, lam):
    """The Jacobians A_d of q_t + sum_d A_d dq/dx_d = 0 for a fluid, in the
    quantities of SeisSol (pprime, v1, v2, v3), whose first is a stress, the
    negative pressure (see getTransposedCoefficientMatrix of the acoustic
    material)."""
    import numpy as np

    jacobians = np.zeros((3, 4, 4))
    for d in range(3):
        jacobians[d, 0, 1 + d] = -lam
        jacobians[d, 1 + d, 0] = -1.0 / rho
    return jacobians


class PlanarWave:
    """A planar wave as Planarwave of Scenarios.cpp sets it up, or the pulse of
    TravellingWave there: the real part of the sum over the modes m of
    a_m r_m exp(i theta_m), theta_m = omega_m t - k.(x - x_0) + phase, with the
    eigenvalues omega_m and the eigenvectors r_m of the operator k.A. The pulse
    is a single period of it, between the zeros at theta = -pi/2 and 3 pi/2.

    `modes` maps the indices of the modes, in the order of their eigenvalues,
    to their amplitudes a_m. The gradient of a pulse jumps where the pulse
    begins and ends, which no polynomial follows, so that it is not compared."""

    def __init__(self, jacobians, kvec, modes, origin=None, phase=0.0, pulse=False):
        import numpy as np

        self.kvec = np.asarray(kvec, dtype=float)
        self.origin = np.zeros(3) if origin is None else np.asarray(origin, dtype=float)
        self.phase = phase
        self.pulse = self.kinks = pulse
        operator = np.einsum("d,dij->ij", self.kvec, jacobians)
        values, vectors = _canonical_eigenvectors(operator)
        modes = {index % len(values): amplitude for index, amplitude in modes.items()}
        self.modes = [
            (values[index].real, amplitude * vectors[:, index])
            for index, amplitude in sorted(modes.items())
        ]
        self.first_velocity = len(values) - 3

    def _modes_at(self, times, point):
        """The complex contribution of every mode at `point`, a row per time."""
        import numpy as np

        distance = float(np.dot(self.kvec, np.asarray(point) - self.origin))
        for omega, vector in self.modes:
            theta = omega * np.asarray(times) - distance + self.phase
            wave = np.exp(1j * theta)
            if self.pulse:
                wave = np.where(
                    (theta > -0.5 * np.pi) & (theta < 1.5 * np.pi), wave, 0.0
                )
            yield wave[:, None] * vector[None, :]

    def state(self, times, point):
        """The quantities at `point`, a row per time."""
        return sum(self._modes_at(times, point)).real

    def velocity_gradient(self, times, point):
        """dv_i/dx_j at `point`, a matrix per time."""
        velocity = sum(self._modes_at(times, point))[:, self.first_velocity :]
        return (-1j * velocity[:, :, None] * self.kvec[None, None, :]).real

    def amplitudes(self, times):
        """The amplitudes of the Fourier mode that the wave is at each time."""
        import numpy as np

        if self.pulse:
            raise SystemExit("a pulse is no Fourier mode")
        return sum(
            np.exp(1j * (omega * np.asarray(times) + self.phase))[:, None]
            * vector[None, :]
            for omega, vector in self.modes
        )


class OceanMode:
    """The mode `mode` of the ocean of the scenarios Ocean_0 to Ocean_2 (Ocean
    in Scenarios.cpp): a layer of the depth `size[2]` below z = 0 over a rigid
    bottom, with gravity at its surface and no pressure at its four sides,
    which lie at x = 0, y = 0, x = size[0] and y = size[1].

    The pressure sin(k_x x) sin(k_y y) sin(omega t) S(z) obeys the wave equation
    where omega^2 = c^2 (k_x^2 + k_y^2 -+ k^2), and has no flow through the
    bottom where omega^2 = +-g k tan(h)(k h), with the hyperbolic functions and
    the upper signs for the gravity mode 0. Both together give k and omega,
    which are solved for here, rather than taken from the scenario."""

    kinks = False

    def __init__(self, mode, rho, lam, gravity, size, solid):
        import numpy as np

        self.rho, self.lam, self.gravity = rho, lam, gravity
        self.size = np.asarray(size, dtype=float)
        self.kx, self.ky = np.pi / self.size[0], np.pi / self.size[1]
        self.hyperbolic = mode == 0
        # the elastic configuration holds the stress of the fluid as a tensor
        self.solid = solid
        depth = self.size[2]
        speed2 = lam / rho
        lateral = self.kx**2 + self.ky**2

        def mismatch(k):
            if self.hyperbolic:
                return speed2 * (lateral - k * k) - gravity * k * math.tanh(k * depth)
            return speed2 * (lateral + k * k) * math.cos(
                k * depth
            ) + gravity * k * math.sin(k * depth)

        if self.hyperbolic:
            low, high = 0.0, math.sqrt(lateral)
        else:
            # a root in every half period of the cosine, from its zero on
            low, high = (mode - 0.5) * math.pi / depth, mode * math.pi / depth
        rising = mismatch(low) < 0.0
        for _ in range(200):
            middle = 0.5 * (low + high)
            if (mismatch(middle) < 0.0) == rising:
                low = middle
            else:
                high = middle
        self.k = 0.5 * (low + high)
        sign = -1.0 if self.hyperbolic else 1.0
        self.omega = math.sqrt(speed2 * (lateral + sign * self.k**2))
        self.b = gravity * self.k / self.omega**2

    def _profiles(self, z):
        """S(z), C(z) = S'(z) / k and C'(z)."""
        import numpy as np

        k, b = self.k, self.b
        if self.hyperbolic:
            sine, cosine = np.sinh(k * z), np.cosh(k * z)
            return sine + b * cosine, cosine + b * sine, k * (sine + b * cosine)
        sine, cosine = np.sin(k * z), np.cos(k * z)
        return sine + b * cosine, cosine - b * sine, -k * (sine + b * cosine)

    def state(self, times, point):
        """The quantities at `point`, a row per time."""
        import numpy as np

        times = np.asarray(times)
        x, y, z = point
        s, c, _ = self._profiles(z)
        factor = 1.0 / (self.omega * self.rho)
        swing = np.cos(self.omega * times)
        stress = -np.sin(self.kx * x) * np.sin(self.ky * y) * s
        stress = stress * np.sin(self.omega * times)
        velocity = [
            factor * self.kx * np.cos(self.kx * x) * np.sin(self.ky * y) * s * swing,
            factor * self.ky * np.sin(self.kx * x) * np.cos(self.ky * y) * s * swing,
            factor * self.k * np.sin(self.kx * x) * np.sin(self.ky * y) * c * swing,
        ]
        none = np.zeros_like(times)
        stresses = [stress] * 3 + [none] * 3 if self.solid else [stress]
        return np.stack(stresses + velocity, axis=1)

    def velocity_gradient(self, times, point):
        """dv_i/dx_j at `point`, a matrix per time."""
        import numpy as np

        x, y, z = point
        s, c, dc = self._profiles(z)
        kx, ky, k = self.kx, self.ky, self.k
        sx, cx = np.sin(kx * x), np.cos(kx * x)
        sy, cy = np.sin(ky * y), np.cos(ky * y)
        # the velocity is a potential flow, whose gradient is symmetric
        gradient = np.array(
            [
                [-kx * kx * sx * sy * s, kx * ky * cx * cy * s, kx * k * cx * sy * c],
                [kx * ky * cx * cy * s, -ky * ky * sx * sy * s, ky * k * sx * cy * c],
                [kx * k * cx * sy * c, ky * k * sx * cy * c, k * dc * sx * sy],
            ]
        ) / (self.omega * self.rho)
        return np.cos(self.omega * np.asarray(times))[:, None, None] * gradient

    def energies(self, times):
        """The energies of the energy output, by their names: that of the
        surface that the mode lifts, the two of the water and its momentum."""
        import numpy as np

        depth = self.size[2]
        nodes, weights = np.polynomial.legendre.leggauss(40)
        z = 0.5 * depth * (nodes - 1.0)
        weights = 0.5 * depth * weights
        s, c, _ = self._profiles(z)
        s2, c2 = float(weights @ s**2), float(weights @ c**2)
        c1 = float(weights @ c)
        area = 0.25 * self.size[0] * self.size[1]
        lateral = self.kx**2 + self.ky**2
        sine = np.sin(self.omega * np.asarray(times))
        cosine = np.cos(self.omega * np.asarray(times))
        lift = self.k / (self.omega**2 * self.rho)
        return {
            "gravitational_potential_energy": (
                0.5 * self.rho * self.gravity * lift**2 * area * sine**2
            ),
            "acoustic_potential_energy": 0.5 / self.lam * area * s2 * sine**2,
            "acoustic_kinetic_energy": (
                0.5 * area * (lateral * s2 + self.k**2 * c2) * cosine**2
            )
            / (self.omega**2 * self.rho),
            "momentumZ": (
                self.k / self.omega * 4.0 / (self.kx * self.ky) * c1 * cosine
            ),
        }


def exact_waves(parameters, medium, manifest, equations, simulations):
    """The exact solution of the wave that a case starts from, one per
    simulation of the run, and the energies of each by the names of the energy
    output, as functions of the time. The mesh of the case is that of
    `manifest`, and its medium the homogeneous one of `medium`."""
    import numpy as np

    rho, lam = float(medium["rho"]), float(medium["lambda"])
    mu = float(medium.get("mu", 0.0))
    solid = equations != "acoustic"
    size = np.array(manifest["spec"]["size"], dtype=float)
    jacobians = (
        _elastic_jacobians(rho, mu, lam) if solid else _acoustic_jacobians(rho, lam)
    )
    initial = parameters.get("IniCondition", "cICType").strip("'\"").lower()

    def vector(name):
        value = parameters.get("IniCondition", name)
        return None if value is None else [float(v) for v in value.strip("'\"").split()]

    if initial.startswith("ocean_"):
        gravity = float(parameters.get("equations", "GravitationalAcceleration"))
        mode = OceanMode(int(initial[-1]), rho, lam, gravity, size, solid)
        return [(mode, mode.energies)] * simulations
    if initial == "travelling":
        amplitudes = {
            index: value for index, value in enumerate(vector("ampField")) if value
        }
        wave = PlanarWave(
            jacobians,
            vector("kVec"),
            amplitudes,
            origin=vector("origin"),
            phase=0.5 * np.pi,
            pulse=True,
        )
        return [(wave, None)] * simulations
    if initial == "planarwave":
        # the modes that Planarwave sets up: P against k in a fluid of the
        # acoustic configurations, P along k in one of the elastic ones, with
        # S2 against k in a solid
        modes = {0: 1.0} if not solid else {1: 1.0, -1: 1.0} if mu > 0.0 else {-1: 1.0}
        volume = float(np.prod(size))
        waves = []
        for simulation in range(simulations):
            phase = 2.0 * np.pi * simulation / simulations
            wave = PlanarWave(jacobians, vector("kVec"), modes, phase=phase)

            def energies(times, wave=wave):
                states = wave.amplitudes(times)
                if mu > 0.0:
                    kinetic, strain = _wave_energies(states, rho, mu, lam, volume)
                    return {
                        "elastic_kinetic_energy": kinetic,
                        "elastic_strain_energy": strain,
                    }
                speed = np.sum(np.abs(states[:, wave.first_velocity :]) ** 2, axis=1)
                return {
                    "acoustic_kinetic_energy": 0.25 * rho * volume * speed,
                    "acoustic_potential_energy": (
                        0.25 / lam * volume * np.abs(states[:, 0]) ** 2
                    ),
                }

            waves.append((wave, energies))
        return waves
    raise SystemExit(f"no exact wave for the initial condition {initial}")


def _command_wave(args):
    """Hold the receivers of a wave, with the rotation and the strain rate where
    the case writes them, and its energies against its exact solution (see
    exact_waves)."""
    import fault1d
    import numpy as np

    result = {"name": f"exact-{args.name}"}
    case, returncode = case_to_judge(args, result)
    if case is None:
        return returncode

    work = Path(args.work)
    capabilities = case["capabilities"]
    parameters = ParameterFile((work / "parameters.par").read_text(encoding="utf-8"))
    manifest = json.loads(Path(args.mesh_manifest).read_text(encoding="utf-8"))
    materials = fault1d.read_constant_maps(
        work / parameters.get("equations", "MaterialFileName")
    )
    medium = dict(materials.get(None, {}))
    medium.update(materials.get(1, {}))
    equations = capabilities["equations"]
    simulations = simulation_count(parameters, capabilities)
    waves = exact_waves(parameters, medium, manifest, equations, simulations)
    prefix = Path(parameters.get("Output", "OutputFile") or "output/out")
    paths = sorted((work / prefix.parent).glob(f"{prefix.name}-receiver-*.dat"))
    if not paths:
        raise SystemExit("the case wrote no receivers")

    stresses = (
        ["pprime"]
        if equations == "acoustic"
        else [f"s_{c}" for c in ("xx", "yy", "zz", "xy", "yz", "xz")]
    )
    # the columns of the receivers by what they are judged as, and the exact
    # values in their order
    velocities = ["v1", "v2", "v3"]
    rotations = ["rot1", "rot2", "rot3"]
    strain_rates = ["epsxx", "epsxy", "epsxz", "epsyy", "epsyz", "epszz"]
    pairs = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
    errors, scales = {}, {}

    def compare(kind, recorded, exact, scale=None):
        scale = float(np.max(np.abs(exact if scale is None else scale)))
        errors[kind] = _larger(
            errors.get(kind, 0.0), float(np.max(np.abs(recorded - exact)))
        )
        scales[kind] = max(scales.get(kind, 0.0), scale)

    for path in paths:
        names, rows = read_receiver(path)
        rows = np.array(rows)
        header = read_receiver_header(path)
        point = np.array([float(header[f"x{axis}"][0]) for axis in (1, 2, 3)])
        times = rows[:, names.index("Time")]

        def recorded(columns, simulation):
            return rows[:, [columns_of(names, name)[simulation] for name in columns]]

        derived = {quantity_of(name) for name in names}
        for simulation, (wave, _) in enumerate(waves):
            state = wave.state(times, point)
            stress, velocity = state[:, : len(stresses)], state[:, len(stresses) :]
            compare("stress", recorded(stresses, simulation), stress)
            compare("velocity", recorded(velocities, simulation), velocity)
            if wave.kinks:
                continue
            gradient = wave.velocity_gradient(times, point)
            if "rot1" in derived:
                rotation = np.stack(
                    [
                        gradient[:, 2, 1] - gradient[:, 1, 2],
                        gradient[:, 0, 2] - gradient[:, 2, 0],
                        gradient[:, 1, 0] - gradient[:, 0, 1],
                    ],
                    axis=1,
                )
                # a P wave does not rotate: relative to the gradient all the same
                compare("rotation", recorded(rotations, simulation), rotation, gradient)
            if "epsxx" in derived:
                symmetric = 0.5 * (gradient + gradient.transpose(0, 2, 1))
                strain_rate = np.stack([symmetric[:, i, j] for i, j in pairs], axis=1)
                compare("strain-rate", recorded(strain_rates, simulation), strain_rate)

    if energy_file(work, prefix).exists():
        written = read_energies(energy_file(work, prefix))
        for simulation, (_, energies) in enumerate(waves):
            if energies is None:
                raise SystemExit(
                    "the energies of this wave have no exact solution here"
                )
            for name in energies(np.zeros(1)):
                if (name, simulation) not in written:
                    raise SystemExit(f"the energy output holds no {name}")
                times, values = map(np.asarray, written[(name, simulation)])
                compare(f"energy-{name}", values, energies(times)[name])

    deviations = {kind: error / scales[kind] for kind, error in errors.items()}
    # the case itself has a key in the same table, for the errors that SeisSol reports
    key = "{}/{}/o{}/{}".format(
        result["name"], equations, capabilities["order"], capabilities["precision"]
    )
    if capabilities["fused"] > 1:
        key += "/s{}".format(capabilities["fused"])
    problems = judge_deviations(args.thresholds, key, deviations, args.record)
    result["configuration"] = key
    result["status"] = "run"
    result["deviations"] = deviations
    result["problems"] = problems
    record(args.result, result)
    for problem in problems:
        print(f"error: {problem}", file=sys.stderr)
    return 1 if problems else 0


# --------------------------------------------------------------------------
# outputs against receivers
# --------------------------------------------------------------------------


def cell_map(handle):
    """The map of the cells of an open mesh file, by which SeisSol places what is in
    them: a function of a cell, of some of its vertices, by their places in the
    cell, and of barycentric coordinates in the simplex of these."""
    import minimesh
    import numpy as np

    coords = handle["geometry"][:]
    connect = handle["connect"][:].astype(np.int64)
    midpoints = minimesh.read_midpoints(handle)
    first, second = np.array(minimesh.GMSH_EDGES).T

    def place(cell, vertices, weights):
        at = np.zeros(4)
        at[list(vertices)] = weights
        corners = coords[connect[cell]]
        if midpoints is None:
            return at @ corners
        return (at * (2.0 * at - 1.0)) @ corners + (
            4.0 * at[first] * at[second]
        ) @ midpoints[cell]

    return place


def output_points(mesh, degree):
    """Points at which receivers can be held against the outputs of the wave
    field and of the free surface: one strictly inside every cell of the file
    `mesh`, and one strictly inside every face of them on the free surface.
    There, a point has a single value, whereas the cells that share a face
    differ on it.

    Every other one is a node of an output of nodal values of the degree
    `degree` (a vtkorder), going through its inner nodes from cell to cell,
    and the others are centers of the subcells of an output of values per
    cell which splits every cell, or face, into four. In a mesh of curved
    cells, all of them are nodes: such an output tells where the corners of a
    subcell are, whose mean is not its center there.

    And points for on-fault receivers: all inner nodes of the faces of the fault,
    if there is one, of such an output."""
    import itertools

    import h5py
    import minimesh
    import numpy as np

    with h5py.File(mesh, "r") as handle:
        connect = handle["connect"][:].astype(np.int64)
        boundary_format, _, _ = minimesh.infer_formats(handle)
        tags = minimesh.decode_boundary(handle["boundary"][:], boundary_format)
        curved = minimesh.read_midpoints(handle) is not None
        place = cell_map(handle)

    def nodes(corners):
        inner = itertools.product(range(1, degree), repeat=corners)
        return [np.array(node) / degree for node in inner if sum(node) == degree]

    # a tetrahedron is split at its centroid, a triangle at the middles of its edges
    centers = {
        4: [(np.full(4, 5.0) - 4.0 * corner) / 16.0 for corner in np.eye(4)],
        3: [(np.ones(3) + 3.0 * corner) / 6.0 for corner in np.eye(3)]
        + [np.full(3, 1.0 / 3.0)],
    }
    cells = [(cell, range(4)) for cell in range(connect.shape[0])]
    faces = [
        (cell, minimesh.FACE_VERTICES[side])
        for cell, side in zip(*np.nonzero(tags == minimesh.FACE_TYPES["free-surface"]))
    ]
    points = []
    for simplices, corners in ((cells, 4), (faces, 3)):
        choices = [nodes(corners)]
        if not curved:
            choices.append(centers[corners])
        for index, (cell, vertices) in enumerate(simplices):
            choice = choices[index % len(choices)]
            weights = choice[index // len(choices) % len(choice)]
            points.append(place(cell, vertices, weights))
    # (the cells on both sides of a face of the fault have the same points on it)
    fault = {
        frozenset(connect[cell, list(minimesh.FACE_VERTICES[side])]): (cell, side)
        for cell, side in zip(
            *np.nonzero(tags == minimesh.FACE_TYPES["dynamic-rupture"])
        )
    }
    on_fault = [
        place(cell, minimesh.FACE_VERTICES[side], weights)
        for cell, side in fault.values()
        for weights in nodes(3)
    ]
    return np.array(points), np.array(on_fault)


# the force and the moment, times a rate of up to one, of the point sources of write_sources(): in the
# cells of the small meshes, they make about the velocities and the stresses of the initial states
SOURCE_FORCE = (1.0e10, -0.6e10, 0.8e10)
SOURCE_MOMENT = (
    (1.0e13, 3.5e12, -2.0e12),
    (3.5e12, -5.5e12, 2.5e12),
    (-2.0e12, 2.5e12, 1.5e12),
)


def write_sources(path, mesh, media, step, steps):
    """Write a point source for every cell of the file `mesh` that is of one of the
    `media`, the last digits of the groups of cells, into the file `path` (FSRM):
    a force and a moment, each source of a size of its own. Of the places inside the
    cell with some barycentric coordinates, it takes the one that is the farthest in
    the direction in which the media of material-patchwork-varying.yaml change: so
    the material there is not that of the cell on average. The rate of all sources
    rises and falls linearly, in time steps of the length `step`, within the first
    half of the `steps` of a run."""
    import itertools

    import h5py
    import numpy as np

    places = list(itertools.permutations((0.52, 0.23, 0.14, 0.11)))
    direction = np.array([0.8, 0.5, -0.33])
    with h5py.File(mesh, "r") as handle:
        place = cell_map(handle)
        cells = np.nonzero(np.isin(handle["group"][:] % 10, media))[0]
        points = [
            max((place(cell, range(4), at) for at in places), key=direction.dot)
            for cell in cells
        ]
    if not points:
        raise SystemExit(f"{mesh} has no cell of the media {media} to put a source in")
    # (the golden ratio spreads the sizes over an interval, whatever their number)
    sizes = [0.5 + (0.618034 * index) % 1.0 for index in range(len(points))]
    quarter = max(steps // 4, 1)
    rates = [
        min(sample, 2 * quarter - sample) / quarter for sample in range(2 * quarter + 1)
    ]

    def line(*values):
        return " ".join(repr(float(value)) for value in values)

    lines = ["moment tensor", *(line(*row) for row in SOURCE_MOMENT)]
    lines += ["solid velocity component", line(*SOURCE_FORCE)]
    lines += ["number of point sources", str(len(points))]
    lines += ["x y z strike dip rake area onset"]
    lines += [line(*point, 0, 0, 0, size, 0) for point, size in zip(points, sizes)]
    lines += ["source function: dt, number of samples", f"{step!r} {len(rates)}"]
    lines += ["samples", *([line(*rates)] * len(points))]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def impulse_of_sources(path, times, simulations):
    """What the forces of the point sources in the file `path`, one of write_sources(),
    have given to each of the fused `simulations` up to `times`, which are times of
    samples: by simulation, component and time. The sources are dealt out to the
    simulations in turn."""
    import numpy as np

    lines = path.read_text(encoding="utf-8").splitlines()
    force = np.array(lines[lines.index("solid velocity component") + 1].split(), float)
    start = lines.index("number of point sources")
    count = int(lines[start + 1])
    sources = np.array(
        [row.split() for row in lines[start + 3 : start + 3 + count]], float
    )
    if np.any(sources[:, 3:6] != 0.0) or np.any(sources[:, 7] != 0.0):
        raise SystemExit(f"{path} has sources that are turned or start later on")
    step, samples = lines[start + 4 + count].split()
    rate = np.array(lines[start + 6 + count].split(), float)
    given = np.concatenate(([0.0], np.cumsum(0.5 * (rate[1:] + rate[:-1])))) * float(
        step
    )
    given = np.interp(times, np.arange(int(samples)) * float(step), given)
    sizes = [sources[index::simulations, 6].sum() for index in range(simulations)]
    return np.einsum("s,c,t->sct", sizes, force, given)


def integration_weights(count):
    """The weights with which the values at the first `count` of the points
    0, 1/n, ..., 1 (n = `count`) give the integral over [0, 1], exactly for
    polynomials of a degree below `count`."""
    import numpy as np

    nodes = np.arange(count) / count
    powers = np.arange(count)
    return np.linalg.solve(nodes[None, :] ** powers[:, None], 1.0 / (powers + 1.0))


def kind_of_unknown(quantity):
    """What scale an unknown has: that of the velocities, of the stresses, or, in a
    damaged solid, of its strain or of the damage, a number between 0 and 1."""
    if quantity.startswith("v"):
        return "velocity"
    if quantity.startswith("eps_"):
        return "strain"
    if quantity in ("alpha", "breakage"):
        return "damage"
    return "stress"


def expected_outputs(names, samples, step, substeps, global_steps):
    """What the outputs of the wave field and of the free surface hold at the
    receivers, by the name of the field: its values at the start of every time
    step, by receiver, and the kind of quantity it is, which gives it a scale.

    `samples` are those of the receivers (by receiver, sample and column),
    `substeps` of them per time step, whose first one is at its start. That
    is all there is to the unknowns and to the rotation, which the receivers
    record as well. The outputs int-* and epsxx to epsxz (not the unknowns eps_xx
    to eps_xz of a damaged solid) integrate the unknowns, and the strain rate, by
    adding up their values at the end of every time step times the time step, and
    the displacements integrate the velocities exactly, as
    their expansion within the time step is a polynomial in time. With time
    steps of their own (not `global_steps`), the cells add up others, and both
    are integrated by the trapezoidal rule."""
    import numpy as np

    starts = samples[:, ::substeps]
    steps = samples.shape[1] // substeps
    zero = np.zeros_like(starts[:, :1])
    if global_steps:
        added = step * np.cumsum(starts[:, 1:], axis=1)
        within = samples[:, : steps * substeps].reshape(
            samples.shape[0], steps, substeps, samples.shape[2]
        )
        weights = integration_weights(substeps)
        moved = step * np.cumsum(np.einsum("j,rnjc->rnc", weights, within), axis=1)
    else:
        between = 0.5 * (samples[:, 1:] + samples[:, :-1]) * (step / substeps)
        added = moved = np.cumsum(between, axis=1)[:, substeps - 1 :: substeps]
    added = np.concatenate((zero, added), axis=1)
    moved = np.concatenate((zero, moved), axis=1)

    fields = {}
    for column, label in enumerate(names):
        quantity, _, simulation = label.rstrip("]").partition("[")
        # the outputs count the fused simulations from one, the receivers from zero
        suffix = f"-{int(simulation) + 1}" if simulation else ""
        if quantity.startswith("eps") and not quantity.startswith("eps_"):
            fields[f"{quantity}{suffix}"] = ("added-strain", added[:, :, column])
        elif quantity.startswith("rot"):
            fields[f"{quantity}{suffix}"] = ("rotation", starts[:, :, column])
        elif quantity != "Time":
            kind = kind_of_unknown(quantity)
            fields[f"{quantity}{suffix}"] = (kind, starts[:, :, column])
            fields[f"int-{quantity}{suffix}"] = (f"int-{kind}", added[:, :, column])
            if quantity in ("v1", "v2", "v3"):
                name = f"u{quantity[1:]}{suffix}"
                fields[name] = ("displacement", moved[:, :, column])
    return fields


def field_outputs(work, prefix, kind):
    """The outputs of the run in `work` of the kind `kind`, volume or
    surface, one or several of them (cf. &OutputVolume<n>)."""
    prefix = Path(prefix)
    # the volume output has been called wavefield, too
    names = "(volume|wavefield)" if kind == "volume" else kind
    pattern = re.escape(prefix.name) + f"-{names}" + r"\d*\.(xdmf|vtkhdf)"
    return sorted(
        path
        for path in (work / prefix.parent).iterdir()
        if re.fullmatch(pattern, path.name)
    )


def nearest_points(points, positions):
    """The point of an output nearest to each of `positions`: its cell, its
    place in the cell, and the distance."""
    import numpy as np

    flat = points.reshape(-1, 3)
    distances = np.empty(len(positions))
    nearest = np.empty(len(positions), dtype=np.int64)
    for index, position in enumerate(positions):
        squares = np.sum((flat - position) ** 2, axis=1)
        nearest[index] = np.argmin(squares)
        distances[index] = np.sqrt(squares[nearest[index]])
    cells, places = np.unravel_index(nearest, points.shape[:2])
    return cells, places, distances


def _command_outputs(args):
    """Hold the outputs of the wave field and of the free surface of a case
    against its receivers, which its run put at points of both (see
    output_points). In a run in several configurations, a receiver records the
    quantities of the material of its cell; the outputs hold those of all of
    them, and no number where a cell does not have one."""
    import numpy as np

    result = {"name": f"outputs-{args.name}"}
    case, returncode = case_to_judge(args, result)
    if case is None:
        return returncode

    work = Path(args.work)
    parameters = ParameterFile((work / "parameters.par").read_text(encoding="utf-8"))
    prefix = Path(parameters.get("Output", "OutputFile") or "output/out")
    directory = work / prefix.parent
    paths = sorted(directory.glob(f"{prefix.name}-receiver-*.dat"))
    headers = [read_receiver_header(path) for path in paths]
    positions = np.array(
        [[float(header[f"x{axis}"][0]) for axis in (1, 2, 3)] for header in headers]
    )
    recorded = [read_receiver(path) for path in paths]

    step = args.timestep
    substeps = round(step / float(parameters.get("Output", "pickdt")))
    # the receivers by the names of what they record, and what the outputs hold there
    members = {}
    for index, (names, _) in enumerate(recorded):
        members.setdefault(tuple(names), []).append(index)
    expected = {}
    for names, indices in members.items():
        samples = np.array([recorded[index][1] for index in indices])
        times = np.arange(samples.shape[1]) * (step / substeps)
        if not np.array_equal(
            samples[:, :, 0], np.broadcast_to(times, samples.shape[:2])
        ):
            raise SystemExit(
                "the receivers do not sample at the parts of the time steps"
            )
        expected[names] = expected_outputs(
            names,
            samples,
            step,
            substeps,
            parameters.get("Discretization", "ClusteredLTS") == "1",
        )
    tolerance = (
        args.tolerance_single
        if case["capabilities"].get("precision") == "single"
        else args.tolerance_double
    )

    worst = {}
    problems = []
    outputs = []
    missing = {names: set(fields) for names, fields in expected.items()}
    for kind in ("volume", "surface"):
        found = field_outputs(work, prefix, kind)
        if not found:
            problems.append(f"the case wrote no output of the {kind}")
        outputs += found
    for path in outputs:
        times, points, fields = read_field_output(path)
        cell, point, distances = nearest_points(points, positions)
        extent = np.max(np.ptp(points, axis=(0, 1)))
        here = distances <= 1e-9 * extent
        label = path.name[len(prefix.name) + 1 :]
        print(
            f"{label}: {int(np.count_nonzero(here))} of {len(positions)} receivers at its "
            f"points, {len(fields)} fields at {len(times)} times"
        )
        steps = np.rint(times / step).astype(int)
        compared = {}
        for names, indices in members.items():
            # A poroelastic cell predicts a time step by a polynomial that meets the unknowns at
            # its start only weakly. The receivers sample the predictor, and so do not record the
            # unknowns there; the displacements integrate it as well.
            weak_start = any(name.partition("[")[0] == "v1_f" for name in names)
            at = np.array(indices)
            held = here[at]
            at = at[held]
            for name in fields.keys() & expected[names].keys():
                kind, reference = expected[names][name]
                # (the receivers do not sample the end of the run, which has no time step after it)
                known = steps < reference.shape[1]
                if not np.any(held) or not np.any(known):
                    continue
                missing[names].discard(name)
                written = fields[name][known][:, cell[at], point[at]]
                exact = reference[held][:, steps[known]].T
                key = (kind, weak_start and kind != "displacement")
                largest, scale = compared.get(key, (0.0, 0.0))
                compared[key] = (
                    _larger(largest, float(np.max(np.abs(written - exact)))),
                    max(scale, float(np.max(np.abs(exact)))),
                )
            elsewhere = set().union(*expected.values()) - expected[names].keys()
            for name in sorted(fields.keys() & elsewhere):
                if not np.all(np.isnan(fields[name][:, cell[at], point[at]])):
                    problems.append(
                        f"{label}: {name} has a value where the material does not have it"
                    )
        if not compared:
            problems.append(f"{label}: no value at a point and a time of the receivers")
        for (kind, weak), (largest, scale) in compared.items():
            deviation = largest / scale if scale > 0.0 else largest
            allowed = max(tolerance, args.tolerance_weak_start) if weak else tolerance
            entry = f"{label}:{kind}"
            worst[entry] = _larger(worst.get(entry, 0.0), deviation)
            if not deviation <= allowed:
                problems.append(
                    f"{label}: the {kind} deviates from the receivers by {deviation:.3g}, above "
                    f"{allowed:.3g}"
                )
    absent = set().union(*missing.values())
    if absent:
        problems.append(f"nothing to compare for {', '.join(sorted(absent))}")
    print(
        "largest deviations from the receivers, relative to the largest value of the kind: "
        + ", ".join(f"{key}={value:.3g}" for key, value in sorted(worst.items()))
    )
    result["status"] = "run"
    result["deviations"] = worst
    result["problems"] = problems
    record(args.result, result)
    for problem in problems:
        print(f"error: {problem}", file=sys.stderr)
    return 1 if problems else 0


# what an on-fault receiver takes the wave field for, by the unit; the rest it records is the state
# of the friction law and what that adds up
WAVE_ON_FAULT = {
    "traction": ("T_s", "T_d", "P_n", "Ts0", "Td0", "Pn0"),
    "velocity": ("SRs", "SRd", "u_n"),
}


def _command_fault_outputs(args):
    """Hold the output of the whole fault of a case, one of nodal values, against
    its on-fault receivers, which its run put at nodes of it (see output_points).

    Both have the state of the friction law at the end of a time step. For the
    wave field, the output takes the unknowns there, but a receiver the
    prediction of the step that ends there; only the first sample of a run, or
    of its continuation from a checkpoint, comes from the unknowns as well. So
    what depends on the wave field has to agree up to rounding at the start, and
    up to the error of the method later on."""
    import numpy as np

    result = {"name": f"outputs-{args.name}"}
    case, returncode = case_to_judge(args, result)
    if case is None:
        return returncode
    capabilities = case["capabilities"]
    tolerance = (
        args.tolerance_single
        if capabilities.get("precision") == "single"
        else args.tolerance_double
    )
    work = Path(args.work)
    parameters = ParameterFile((work / "parameters.par").read_text(encoding="utf-8"))
    # (the prediction of a poroelastic cell meets the unknowns only weakly at the start of a step)
    materials = (
        capabilities.get("equations", ""),
        parameters.get("equations", "ConfigMap") or "",
    )
    tolerance_start = (
        max(tolerance, args.tolerance_weak_start)
        if any("poroelastic" in material for material in materials)
        else tolerance
    )
    prefix = Path(parameters.get("Output", "OutputFile") or "output/out")
    paths = [
        path
        for _, path in sorted(
            receiver_files(work, prefix, RECEIVER_KINDS["fault"]).items()
        )
    ]
    headers = [read_receiver_header(path) for path in paths]
    positions = np.array(
        [[float(header[f"x{axis}"][0]) for axis in (1, 2, 3)] for header in headers]
    )
    recorded = [read_receiver(path) for path in paths]
    names = recorded[0][0]
    samples = np.array([rows for _, rows in recorded])
    sampled = samples[0, :, 0]
    problems = []
    if np.any(samples[:, :, 0] != sampled):
        problems.append("the receivers sample at different times")

    # The output of a run that went on from a checkpoint starts after it. The one of the run before,
    # which has been moved out of its way, ends with the unknowns that are in the checkpoint.
    times, fields = [], {}
    for path in sorted((work / prefix.parent).glob(f"{prefix.name}-fault.*vtkhdf")):
        written_at, points, written = read_field_output(path)
        cell, point, distances = nearest_points(points, positions)
        off = np.count_nonzero(distances > 1e-9 * np.max(np.ptp(points, axis=(0, 1))))
        if off > 0:
            problems.append(
                f"{path.name}: {off} of {len(paths)} receivers are at none of its points"
            )
        for step in np.nonzero(np.isin(written_at, sampled))[0]:
            times.append(written_at[step])
            for name, values in written.items():
                fields.setdefault(name, []).append(values[step, cell, point])
        print(f"{path.name}: {len(written_at)} times, {len(written)} fields")
    at = [int(np.nonzero(sampled == time)[0][0]) for time in times]
    print(f"{len(paths)} receivers, {len(times)} times to compare")
    if len(at) < 2 or at[0] != 0:
        problems.append("the output lacks the time of the first sample, or later ones")

    kinds = {}
    for column, name in enumerate(names[1:], start=1):
        quantity = quantity_of(name)
        kind = next(
            (kind for kind, members in WAVE_ON_FAULT.items() if quantity in members),
            quantity,
        )
        # the simulation of a fused run: SRs[1] of a receiver is SRs-1 of the output
        field = quantity + name.removeprefix(quantity).replace("[", "-").rstrip("]")
        if field not in fields:
            problems.append(f"the output has no {field}")
            continue
        kinds.setdefault(kind, []).append((column, field))
    compared = {field for members in kinds.values() for _, field in members}
    for field in sorted(fields.keys() - compared):
        problems.append(f"the receivers record no {field}")
    worst = {}
    for kind, members in kinds.items():
        exact = np.stack([samples[:, at, column] for column, _ in members])
        written = np.stack([np.transpose(fields[field]) for _, field in members])
        differences = np.abs(written - exact)
        for when, chosen, allowed in (
            ("start", slice(0, 1), tolerance_start),
            (
                "later",
                slice(1, None),
                args.tolerance_method if kind in WAVE_ON_FAULT else tolerance,
            ),
        ):
            largest = float(np.max(differences[:, :, chosen], initial=0.0))
            scale = float(np.max(np.abs(exact[:, :, chosen]), initial=0.0))
            deviation = largest / scale if scale > 0.0 else largest
            worst[f"{when}:{kind}"] = deviation
            if not deviation <= allowed:
                problems.append(
                    f"{when}, the {kind} deviates from the receivers by {deviation:.3g}, "
                    f"above {allowed:.3g}"
                )
    print(
        "largest deviations from the receivers, relative to the largest value of the kind: "
        + ", ".join(f"{key}={value:.3g}" for key, value in sorted(worst.items()))
    )
    result["status"] = "run"
    result["deviations"] = worst
    result["problems"] = problems
    record(args.result, result)
    for problem in problems:
        print(f"error: {problem}", file=sys.stderr)
    return 1 if problems else 0


def _command_coverage(args):
    """Check that every declared case was run somewhere, not just skipped."""
    declared = json.loads(Path(args.declared).read_text(encoding="utf-8"))
    results = {}
    for path in sorted(Path(args.results).glob("*.json")):
        payload = json.loads(path.read_text(encoding="utf-8"))
        results[payload["name"]] = payload

    ran = [name for name, payload in results.items() if payload["status"] == "run"]
    skipped = {
        name: payload["reason"]
        for name, payload in results.items()
        if payload["status"] == "skipped"
    }
    absent = [case["name"] for case in declared["cases"] if case["name"] not in results]

    print(f"declared {len(declared['cases'])}, ran {len(ran)}, skipped {len(skipped)}")
    for name, reason in sorted(skipped.items()):
        print(f"  skipped {name}: {'; '.join(reason)}")
    for name in absent:
        print(f"  no result {name}")

    if args.history:
        history = Path(args.history)
        seen = (
            json.loads(history.read_text(encoding="utf-8")) if history.exists() else {}
        )
        for name in ran:
            seen[name] = True
        history.write_text(json.dumps(seen, indent=2, sort_keys=True) + "\n", "utf-8")
        never = [
            case["name"] for case in declared["cases"] if not seen.get(case["name"])
        ]
        if never:
            # a case no build has ever run is a hole in the matrix, and it looks
            # exactly like a passing suite unless it is called out
            print("never run by any build:", file=sys.stderr)
            for name in sorted(never):
                print(f"  {name}", file=sys.stderr)
            return 1

    if absent and args.require_results:
        return 1
    return 0


def main(argv=None):
    """Reads the command line; runs a case, or holds the outputs of runs against each
    other, against a snapshot or against an exact solution."""
    parser = argparse.ArgumentParser(description="run a SeisSol verification case")
    commands = parser.add_subparsers(dest="command", required=True)

    run = commands.add_parser("run", help="run a single case")
    run.add_argument("--name", required=True)
    run.add_argument("--binary", required=True)
    run.add_argument(
        "--seissol-configuration",
        help="the configuration of the executable to run, as SEISSOL_CONFIGURATION takes it",
    )
    run.add_argument("--capabilities", required=True)
    run.add_argument("--case-dir", required=True)
    run.add_argument("--work-dir", required=True)
    run.add_argument("--mesh", required=True)
    run.add_argument("--mesh-manifest", help="the generator's manifest of the mesh")
    run.add_argument(
        "--generate-mesh",
        action="store_true",
        help="let SeisSol generate the mesh of the manifest with its cube generator",
    )
    run.add_argument("--parameters", required=True)
    run.add_argument(
        "--output-points",
        type=int,
        metavar="DEGREE",
        help="put the volume receivers at points of the outputs of the wave field and of the "
        "free surface, of nodal values of this degree and of values per cell",
    )
    run.add_argument(
        "--sources",
        metavar="DIGITS",
        help="put a point source into every cell of the media whose digits these are, the last "
        "ones of the groups of the mesh",
    )
    run.add_argument(
        "--ring",
        action="store_true",
        help="write the initial state of the oscillation of a ring in the media of the case "
        "(see ring.py) into inicondition-ring.yaml",
    )
    run.add_argument("--result")
    run.add_argument("--ranks", type=int, default=1)
    run.add_argument("--threads", type=int, default=1)
    run.add_argument("--steps", type=int)
    run.add_argument("--timestep", type=float)
    run.add_argument(
        "--set-anelastic",
        action="append",
        default=[],
        metavar="SECTION.KEY=VALUE",
        help="an override that only a build with anelastic mechanisms takes, "
        "before those of --set",
    )
    run.add_argument(
        "--lts",
        action="store_true",
        help="step locally, at the rate 2; the time step then only samples the "
        "volume receivers and sets the end time with the steps",
    )
    run.add_argument(
        "--lts-speedup",
        type=float,
        help="with --lts, require that global time stepping would take this many times "
        "the cell updates of the clusters",
    )
    run.add_argument("--mpiexec", default="")
    # these are passed as --flag=value because their values start with a dash,
    # which argparse would otherwise read as the next option
    run.add_argument("--numproc-flag", default="-n")
    run.add_argument(
        "--mpiexec-flag", action="append", default=[], dest="mpiexec_flags"
    )
    # what a run on a single rank is started under, a word each, e.g. mpirun -np 1
    run.add_argument("--launcher", action="append", default=[])
    run.add_argument("--set", action="append", default=[], metavar="SECTION.KEY=VALUE")
    run.add_argument(
        "--config-map",
        action="append",
        default=[],
        metavar="GROUP,...:CONFIGURATION",
        help="an entry of equations.ConfigMap, whose separator CMake takes for its own",
    )
    run.add_argument("--env", action="append", default=[], metavar="NAME=VALUE")
    run.add_argument("--file", action="append", default=[], metavar="NAME")
    run.add_argument("--require", action="append", default=[], metavar="KEY=VALUE")
    run.add_argument(
        "--activity",
        action="append",
        default=[],
        metavar="COLUMN:THRESHOLD",
        help="insist that the run actually excited something",
    )
    run.add_argument(
        "--at-most",
        action="append",
        default=[],
        metavar="COLUMN[|COLUMN...]:BOUND[:SINGLE]",
        help="insist that no value of the columns exceeds the bound in size",
    )
    run.add_argument(
        "--thresholds", help="judge the analytical error against this table"
    )
    run.add_argument(
        "--thresholds-by",
        choices=("case", "mesh"),
        help="the keys of the table start with the name of the case or of the mesh",
    )
    run.add_argument(
        "--record",
        action="store_true",
        default=bool(os.environ.get("SEISSOL_RECORD_THRESHOLDS")),
        help="print the observed errors in a form that can be pasted into the table",
    )
    run.add_argument(
        "--expect-failure",
        metavar="REGEX",
        help="require the run to fail with a log line matching REGEX",
    )
    run.add_argument(
        "--expect-summary",
        action="append",
        default=[],
        metavar="PATH=VALUE",
        help="require a value of the run summary, e.g. simulation.cellUpdates=960",
    )
    run.add_argument(
        "--expect-log",
        action="append",
        default=[],
        metavar="REGEX",
        help="require a match in the log of the run",
    )
    run.add_argument(
        "--expect-quantities",
        action="append",
        default=[],
        metavar="OUTPUT=NAMES",
        help="require the quantities of an Xdmf output, separated by blanks, e.g. volume=v1 v2",
    )
    run.add_argument(
        "--expect-zero",
        action="store_true",
        help="require every recorded value to be exactly zero",
    )
    run.add_argument(
        "--restart",
        type=int,
        metavar="STEP",
        help="run up to this step first, and restart from its checkpoint",
    )
    run.add_argument(
        "--restart-set",
        action="append",
        default=[],
        metavar="SECTION.KEY=VALUE",
        help="an override for the restart only",
    )
    run.add_argument("--no-finite-check", dest="require_finite", action="store_false")
    run.set_defaults(require_finite=True, func=_command_run)

    compare = commands.add_parser("compare", help="compare two runs against each other")
    compare.add_argument("--name", required=True)
    compare.add_argument(
        "--reference", required=True, help="working directory of the reference"
    )
    compare.add_argument(
        "--candidate", required=True, help="working directory of the candidate"
    )
    compare.add_argument("--reference-result", required=True)
    compare.add_argument("--candidate-result", required=True)
    compare.add_argument("--prefix", default="output/mini")
    compare.add_argument(
        "--tolerance",
        type=float,
        default=0.0,
        help="largest permitted relative difference; zero demands identical files",
    )
    compare.add_argument(
        "--tolerance-single",
        type=float,
        help="the tolerance where the candidate ran in single precision",
    )
    compare.add_argument(
        "--floor",
        type=float,
        default=1e-30,
        help="denominator floor, so that two near-zero values do not look far apart",
    )
    compare.add_argument(
        "--simulations",
        action="append",
        default=[],
        type=simulation_pair,
        metavar="REFERENCE:CANDIDATE",
        help="compare these simulations only, counted from zero; repeatable",
    )
    compare.add_argument(
        "--receivers",
        choices=sorted(RECEIVER_KINDS),
        default="all",
        help="compare the receivers of this kind only",
    )
    compare.add_argument(
        "--negate",
        action="append",
        default=[],
        metavar="COLUMN",
        help="compare this column with the opposite sign of the candidate; repeatable",
    )
    compare.add_argument(
        "--column",
        action="append",
        default=[],
        metavar="QUANTITY",
        help="compare this quantity alone, by its name in both runs; repeatable",
    )
    compare.add_argument(
        "--scale",
        choices=("value", "column", "vector"),
        default="value",
        help="relate a difference to the larger of the two values, to the "
        "largest value of the column in the reference, or to that of all "
        "components of the vector the column belongs to",
    )
    compare.add_argument(
        "--until",
        type=float,
        metavar="TIME",
        help="the candidate ends at this time: hold it against the reference up to then",
    )
    compare.add_argument(
        "--restarted",
        type=float,
        metavar="TOLERANCE",
        help="the candidate went on from a checkpoint, from which on its on-fault "
        "receivers are compared, the first sample to this tolerance",
    )
    compare.add_argument(
        "--decay",
        type=float,
        default=0.0,
        metavar="RATE",
        help="the candidate is the reference times exp(-RATE t)",
    )
    compare.add_argument(
        "--energies",
        type=float,
        metavar="TOLERANCE",
        help="compare the energy output as well, each quantity to this "
        "tolerance relative to its largest value",
    )
    compare.add_argument("--result")
    compare.set_defaults(func=_command_compare)

    snapshot = commands.add_parser(
        "snapshot", help="compare a run with its stored reference, or store it"
    )
    snapshot.add_argument("--name", required=True)
    snapshot.add_argument("--case-result", required=True)
    snapshot.add_argument("--work", required=True)
    snapshot.add_argument("--prefix", default="output/mini")
    snapshot.add_argument("--reference-dir", required=True)
    snapshot.add_argument("--key", required=True, help="configuration key template")
    snapshot.add_argument("--capabilities", required=True)
    snapshot.add_argument("--environment", required=True)
    snapshot.add_argument("--source-dir", help="for recording the commit")
    snapshot.add_argument("--configuration", default="", help="what this build is")
    snapshot.add_argument(
        "--only-configurations",
        nargs="*",
        default=[],
        help="build configurations that keep references; empty means all of them",
    )
    snapshot.add_argument("--tolerance-double", type=float, default=0.0)
    snapshot.add_argument("--tolerance-single", type=float, default=0.0)
    snapshot.add_argument(
        "--update",
        action="store_true",
        help="store the run as the reference; SEISSOL_UPDATE_SNAPSHOTS=1 does the same",
    )
    snapshot.add_argument("--result")
    snapshot.set_defaults(func=_command_snapshot)

    exact = commands.add_parser(
        "exact",
        help="hold a rupture on fault1d, or one on fault2d, against its exact solution",
    )
    exact.add_argument("--name", required=True)
    exact.add_argument("--case-result", required=True)
    exact.add_argument("--work", required=True)
    exact.add_argument("--mesh-manifest", required=True)
    exact.add_argument("--capabilities", required=True)
    exact.add_argument("--thresholds", required=True)
    exact.add_argument(
        "--substeps",
        type=int,
        default=8,
        help="steps of the exact integration per sample of the receivers; on a "
        "mesh periodic across the fault, the spectral method takes two",
    )
    exact.add_argument(
        "--points",
        type=int,
        default=1024,
        help="points along y of the spectral method, on a mesh periodic across "
        "the fault; the fault receivers have to lie on them",
    )
    exact.add_argument(
        "--solutions",
        help="where to keep the spectral solutions at the receivers, which the "
        "configurations of a build share; without it, each comparison computes "
        "its own",
    )
    exact.add_argument(
        "--record",
        action="store_true",
        default=bool(os.environ.get("SEISSOL_RECORD_THRESHOLDS")),
        help="print the deviations in a form that can be pasted into the table",
    )
    exact.add_argument("--result")
    exact.set_defaults(func=_command_exact)

    strip = commands.add_parser(
        "strip",
        help="hold a rupture along a strip of a fault against the energy it has: whether it "
        "runs on, and the slip it leaves behind",
    )
    strip.add_argument("--name", required=True)
    strip.add_argument("--case-result", required=True)
    strip.add_argument("--work", required=True)
    strip.add_argument("--mesh-manifest", required=True)
    strip.add_argument("--thresholds", required=True)
    strip.add_argument(
        "--record",
        action="store_true",
        default=bool(os.environ.get("SEISSOL_RECORD_THRESHOLDS")),
        help="print the deviations in a form that can be pasted into the table",
    )
    strip.add_argument("--result")
    strip.set_defaults(func=_command_strip)

    plastic = commands.add_parser(
        "plastic",
        help="hold a uniform state that yields, or a planar wave through a material "
        "without yield, against its exact relaxation",
    )
    plastic.add_argument("--name", required=True)
    plastic.add_argument("--case-result", required=True)
    plastic.add_argument("--work", required=True)
    plastic.add_argument("--mesh-manifest", required=True)
    plastic.add_argument("--result")
    plastic.add_argument(
        "--tolerance-double",
        type=float,
        help="the tolerance of the uniform state in double precision",
    )
    plastic.add_argument(
        "--tolerance-single",
        type=float,
        help="the tolerance of the uniform state in single precision",
    )
    plastic.add_argument("--thresholds", help="the thresholds of the planar wave")
    plastic.add_argument(
        "--record",
        action="store_true",
        default=bool(os.environ.get("SEISSOL_RECORD_THRESHOLDS")),
        help="print the deviations in a form that can be pasted into the table",
    )
    plastic.set_defaults(func=_command_plastic)

    damage = commands.add_parser(
        "damagewave",
        help="hold a plane wave through a pre-strained damaged solid against the waves "
        "of the tangent of its stress",
    )
    damage.add_argument("--name", required=True)
    damage.add_argument("--case-result", required=True)
    damage.add_argument("--work", required=True)
    damage.add_argument("--mesh-manifest", required=True)
    damage.add_argument("--result")
    damage.add_argument("--thresholds", required=True)
    damage.add_argument(
        "--reference",
        choices=("plane", "column"),
        default="plane",
        help="the waves of a uniform solid (plane), or a column along x of a solid "
        "that varies along x, by Fourier collocation (column)",
    )
    damage.add_argument(
        "--points",
        type=int,
        default=256,
        help="the points of the column of --reference column",
    )
    damage.add_argument(
        "--record",
        action="store_true",
        default=bool(os.environ.get("SEISSOL_RECORD_THRESHOLDS")),
    )
    damage.set_defaults(func=_command_damagewave)

    riemann = commands.add_parser(
        "damageriemann",
        help="hold Riemann problems of a damaged solid along x against finite volumes "
        "on a fine grid",
    )
    riemann.add_argument("--name", required=True)
    riemann.add_argument("--case-result", required=True)
    riemann.add_argument("--work", required=True)
    riemann.add_argument("--mesh-manifest", required=True)
    riemann.add_argument("--result")
    riemann.add_argument("--thresholds", required=True)
    riemann.add_argument(
        "--cells",
        type=int,
        default=4000,
        help="the cells of the finite volumes of the reference along the column",
    )
    riemann.add_argument(
        "--record",
        action="store_true",
        default=bool(os.environ.get("SEISSOL_RECORD_THRESHOLDS")),
        help="print the deviations in a form that can be pasted into the table",
    )
    riemann.set_defaults(func=_command_damageriemann)

    two_waves = commands.add_parser(
        "two-waves",
        help="hold a state of polynomials in matching media against the two waves "
        "along x it splits into",
    )
    two_waves.add_argument("--name", required=True)
    two_waves.add_argument("--case-result", required=True)
    two_waves.add_argument("--work", required=True)
    two_waves.add_argument(
        "--speed", type=float, required=True, help="of the waves, in all of the media"
    )
    two_waves.add_argument(
        "--impedance", type=float, required=True, help="of all of the media"
    )
    two_waves.add_argument(
        "--shear-speed",
        type=float,
        help="of the shear waves, in all of the media; the state has none without it",
    )
    two_waves.add_argument(
        "--shear-impedance", type=float, help="of all of the media to shear waves"
    )
    two_waves.add_argument("--tolerance", type=float, required=True)
    two_waves.add_argument("--result")
    two_waves.set_defaults(func=_command_two_waves)

    wave = commands.add_parser("wave", help="hold a wave against its exact solution")
    wave.add_argument("--name", required=True)
    wave.add_argument("--case-result", required=True)
    wave.add_argument("--work", required=True)
    wave.add_argument("--mesh-manifest", required=True)
    wave.add_argument("--thresholds", required=True)
    wave.add_argument(
        "--record",
        action="store_true",
        default=bool(os.environ.get("SEISSOL_RECORD_THRESHOLDS")),
        help="print the deviations in a form that can be pasted into the table",
    )
    wave.add_argument("--result")
    wave.set_defaults(func=_command_wave)

    balance = commands.add_parser(
        "balance",
        help="hold the momentum and the energy of a case on a periodic mesh to their balances",
    )
    balance.add_argument("--name", required=True)
    balance.add_argument("--case-result", required=True)
    balance.add_argument("--work", required=True)
    balance.add_argument("--tolerance", type=float, required=True)
    balance.add_argument("--result")
    balance.set_defaults(func=_command_balance)

    steady = commands.add_parser(
        "steady", help="hold the receivers of a steady state to the initial one"
    )
    steady.add_argument("--name", required=True)
    steady.add_argument("--case-result", required=True)
    steady.add_argument("--work", required=True)
    steady.add_argument(
        "--speed", type=float, required=True, help="of waves in the media, about"
    )
    steady.add_argument(
        "--impedance", type=float, required=True, help="of the media, about"
    )
    steady.add_argument("--tolerance", type=float, required=True)
    steady.add_argument("--result")
    steady.set_defaults(func=_command_steady)

    for name, body, command in (
        ("ocean", "the oscillation of an ocean on a sphere", _command_ocean),
        ("ring", "the oscillation of a ring of two media", _command_ring),
        ("sheared", "the relaxation of a sheared solid", _command_sheared),
        (
            "graded",
            "the swing of a layer that softens towards its ends",
            _command_graded,
        ),
    ):
        solution = commands.add_parser(name, help=f"hold {body} against the exact one")
        solution.add_argument("--name", required=True)
        solution.add_argument("--case-result", required=True)
        solution.add_argument("--work", required=True)
        solution.add_argument("--capabilities", required=True)
        solution.add_argument("--thresholds", required=True)
        if name in ("sheared", "graded"):
            solution.add_argument("--mesh-manifest", required=True)
        if name == "graded":
            solution.add_argument(
                "--order", type=int, default=5, help="of the Legendre polynomial"
            )
            solution.add_argument(
                "--entry", help="the case whose thresholds hold, if it is another one"
            )
        solution.add_argument(
            "--record",
            action="store_true",
            default=bool(os.environ.get("SEISSOL_RECORD_THRESHOLDS")),
            help="print the deviations in a form that can be pasted into the table",
        )
        solution.add_argument("--result")
        solution.set_defaults(func=command)

    outputs = commands.add_parser(
        "outputs",
        help="hold the outputs of the wave field and of the free surface against receivers "
        "at their points",
    )
    outputs.add_argument("--name", required=True)
    outputs.add_argument("--case-result", required=True)
    outputs.add_argument("--work", required=True)
    outputs.add_argument("--timestep", type=float, required=True)
    outputs.add_argument("--tolerance-double", type=float, required=True)
    outputs.add_argument("--tolerance-single", type=float, required=True)
    outputs.add_argument(
        "--tolerance-weak-start",
        type=float,
        default=2e-2,
        help="the tolerance of the unknowns of a poroelastic material, whose predictor misses "
        "them at the start of a time step",
    )
    outputs.add_argument("--result")
    outputs.set_defaults(func=_command_outputs)

    fault_outputs = commands.add_parser(
        "fault-outputs",
        help="hold the output of the whole fault against on-fault receivers at its points",
    )
    fault_outputs.add_argument("--name", required=True)
    fault_outputs.add_argument("--case-result", required=True)
    fault_outputs.add_argument("--work", required=True)
    fault_outputs.add_argument("--tolerance-double", type=float, required=True)
    fault_outputs.add_argument("--tolerance-single", type=float, required=True)
    fault_outputs.add_argument(
        "--tolerance-method",
        type=float,
        required=True,
        help="for what takes the wave field, after the start",
    )
    fault_outputs.add_argument(
        "--tolerance-weak-start",
        type=float,
        required=True,
        help="for what takes the wave field, at the start of a poroelastic run",
    )
    fault_outputs.add_argument("--result")
    fault_outputs.set_defaults(func=_command_fault_outputs)

    coverage = commands.add_parser(
        "coverage", help="account for declared versus run cases"
    )
    coverage.add_argument("--declared", required=True)
    coverage.add_argument("--results", required=True)
    coverage.add_argument(
        "--history", help="accumulate across builds and fail on holes"
    )
    coverage.add_argument("--require-results", action="store_true")
    coverage.set_defaults(func=_command_coverage)

    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
