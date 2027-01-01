#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

"""Orders the unit tests in tests/ like the sources in src/ (see restructure.py).

A test lies in the directory of what it tests: tests/Core/Geometry/ for src/Core/Geometry/,
tests/Features/DynamicRupture/ for src/Features/DynamicRupture/, and so on. A file Test<Name>.cpp
gathers the tests of a directory, and the gathering files of a layer make one test executable
(MODULES): core, core-mpi (on several ranks), wavepropagation, features and simulation; the
engine test (tests/Engine) stays as it is.

As restructure.py, the script can be replayed on any branch: rules on the paths below tests/ (the
longest matching prefix wins) move the files that exist there, the includes of the tests and the
paths of tests/CMakeLists.txt follow, and the gathering files and the test executables are written
anew from AGGREGATORS and MODULES; a test that no gathering file includes gets reported, as do the
mentions of the old directories elsewhere. Afterwards, run `scripts/ci/header.py --fix tests` (the
include guards follow the paths) and clang-format, e.g. with `pre-commit run --all-files`; both
rewrite files, so never build at the same time.

usage:
  restructure_tests.py plan
  restructure_tests.py apply [--keep-ungathered]
"""

import argparse
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from includegraph import INCLUDE_RE, is_cpp, repo_root, tracked_files  # noqa: E402

DR = "Features/DynamicRupture"
WP = "WavePropagation"

RULES = [
    # the core
    ("Common/", "Core/Common/"),
    ("Monitoring/Unit.t.h", "Core/Common/Unit.t.h"),
    ("Reader/DataTable.t.h", "Core/Data/DataTable.t.h"),
    ("Geometry/", "Core/Geometry/"),
    ("Initializer/FaceMap.t.h", "Core/Geometry/FaceMap.t.h"),
    ("Initializer/PointMapper.t.h", "Core/Geometry/PointMapper.t.h"),
    ("Numerical/Transformations.t.h", "Core/Geometry/Transformations.t.h"),
    ("IO/", "Core/IO/"),
    ("Reader/EasiReader.t.h", "Core/IO/Easi/EasiReader.t.h"),
    ("Parallel/MPI/Distribution.t.h", "Core/IO/MPI/Distribution.t.h"),
    ("Kernel/Common.t.h", "Core/Kernels/Common.t.h"),
    ("Memory/", "Core/Memory/"),
    ("Initializer/DeviceGraph.t.h", "Core/Memory/DeviceGraph.t.h"),
    ("Solver/Settings.t.h", "Core/Memory/SimulationSettings.t.h"),
    ("Parallel/DataCollector.t.h", "Core/Memory/DataCollector.t.h"),
    ("Modules/", "Core/Modules/"),
    ("Monitoring/", "Core/Monitoring/"),
    ("Monitoring/Statistics.t.h", "Core/Numerical/Statistics.t.h"),
    ("Numerical/", "Core/Numerical/"),
    ("Parallel/", "Core/Parallel/"),
    ("Parallel/MPI/HaloCheck.t.h", "Core/TimeStepping/MPI/HaloCheck.t.h"),
    ("Parallel/MPI/MeasuredCosts.t.h", "Core/TimeStepping/MPI/MeasuredCosts.t.h"),
    (
        "Parallel/MPI/StagedMpiHaloTransport.t.h",
        "Core/TimeStepping/MPI/StagedMpiHaloTransport.t.h",
    ),
    ("Solver/TimeStepping/", "Core/TimeStepping/"),
    # (where branches from before master put them into Actor/ keep them)
    (
        "Solver/TimeStepping/AbstractTimeCluster.t.h",
        "Core/TimeStepping/Actor/AbstractTimeCluster.t.h",
    ),
    ("Solver/TimeStepping/ActorState.t.h", "Core/TimeStepping/Actor/ActorState.t.h"),
    ("Initializer/Clustering/", "Core/TimeStepping/Clustering/"),
    ("Initializer/LtsSetup.t.h", "Core/TimeStepping/Layout/LtsSetup.t.h"),
    # the wave propagation
    ("Equations/", f"{WP}/Physics/"),
    ("Model/", f"{WP}/Physics/"),
    ("Kernel/", f"{WP}/Solver/"),
    ("Initializer/BoundaryMappings.t.h", f"{WP}/Setup/BoundaryMappings.t.h"),
    ("Kernel/Receiver.t.h", f"{WP}/Output/Receiver.t.h"),
    ("ResultWriter/", f"{WP}/Output/"),
    # the features
    ("DynamicRupture/", f"{DR}/"),
    ("DynamicRupture/FrictionLaws/", f"{DR}/Solver/"),
    *[
        (f"DynamicRupture/FrictionLaws/{name}.t.h", f"{DR}/Physics/{name}.t.h")
        for name in ("Dual", "RateAndStateCommon", "TPCommon")
    ],
    *[
        (f"Model/{name}", f"{DR}/Setup/{name}")
        for name in (
            "AnisotropicImpedance.t.h",
            "PoroelasticImpedance.t.h",
            "ImpedanceReference.h",
        )
    ],
    ("Kernel/Plasticity.t.h", "Features/Plasticity/Plasticity.t.h"),
    ("SourceTerm/", "Features/SourceTerm/"),
    ("Kernel/PointSourceCluster.t.h", "Features/SourceTerm/PointSourceCluster.t.h"),
    ("Reader/", "Features/SourceTerm/"),
    ("Physics/Scenarios.t.h", "Features/InitialConditions/Scenarios.t.h"),
    (
        "Physics/InstantaneousTimeMirror.t.h",
        "Features/TimeMirror/InstantaneousTimeMirror.t.h",
    ),
    # the composition
    ("Initializer/Parameters/", "Simulation/Parameters/"),
    # the readers of the parameter file: in the core, and those of the features in them
    ("Initializer/ParameterReader.t.h", "Core/Data/ParameterReader.t.h"),
    ("Initializer/Parameters/DRParameters.t.h", f"{DR}/Setup/ReadParameters.t.h"),
    (
        "Initializer/Parameters/InitializationParameters.t.h",
        "Features/InitialConditions/Setup/ReadParameters.t.h",
    ),
    ("Initializer/Preflight.t.h", "Simulation/Preflight.t.h"),
    ("Solver/Estimator.t.h", "Simulation/Estimator.t.h"),
    ("ResultWriter/EnergyOutput.t.h", f"{WP}/Output/Energies.t.h"),
]

# the meshes of the readers of Gambit and netCDF meshes, which SeisSol has no more
REMOVED = ("Geometry/cube4.", "Geometry/scec.")

# the gathering files that stay; all others get replaced by AGGREGATORS
KEPT_AGGREGATORS = ("TestMain.cpp", "Engine/TestEngine.cpp")
AGGREGATOR_RE = re.compile(r"(^|/)(Test\w*|ReaderTest)\.cpp$")

# the tests each gathering file includes, relative to it: "//" starts a comment line, a pair
# (test, macro) is included only if the macro is defined
AGGREGATORS = {
    "Core/Common/TestCommon.cpp": [
        "ConfigDispatch.t.h",
        "ConfigRegistry.t.h",
        "ConfigValue.t.h",
        "IntegerMaskParser.t.h",
        "Iterator.t.h",
        "Json.t.h",
        "RunId.t.h",
        "SegmentMap.t.h",
        "Unit.t.h",
    ],
    "Core/Data/TestData.cpp": ["DataTable.t.h", "ParameterReader.t.h"],
    "Core/Geometry/TestGeometry.cpp": [
        "BoxMesh.t.h",
        "CellTransform.t.h",
        "FaceMap.t.h",
        "FaceTransform.t.h",
        "GmshNodes.t.h",
        "HighOrderPuml.t.h",
        "MeshReader.t.h",
        "PointMapper.t.h",
        "PumlBoundary.t.h",
        "Transformations.t.h",
        "VertexOrderInvariance.t.h",
    ],
    "Core/Geometry/TestGeometryMPI.cpp": [
        "BoxMesh.t.h",
        "HighOrderPuml.t.h",
        "PumlBoundary.t.h",
        "VertexOrderInvariance.t.h",
    ],
    "Core/IO/TestIO.cpp": [
        "AsyncWriter.t.h",
        "BinaryFile.t.h",
        "BufferRegistry.t.h",
        "Contributions.t.h",
        "Csv.t.h",
        "Datatype.t.h",
        "Datatype/Datatype.t.h",
        "Datatype/HDF5Type.t.h",
        "Datatype/Inference.t.h",
        "Datatype/MPIType.t.h",
        "Deduplicate.t.h",
        "Dimension.t.h",
        "Distributor.t.h",
        "Easi/EasiReader.t.h",
        "Geometry.t.h",
        "Grouping.t.h",
        "Hdf5Roundtrip.t.h",
        "Hdf5Table.t.h",
        "HdfWriteRead.t.h",
        "Instruction.t.h",
        "Points.t.h",
        "Pvd.t.h",
        "RunFiles.t.h",
        "WriterModule.t.h",
    ],
    "Core/IO/TestIOMPI.cpp": [
        "MPI/BinaryFileParallel.t.h",
        "MPI/Distribution.t.h",
        "MPI/VtkHdfParallel.t.h",
    ],
    "Core/Kernels/TestKernels.cpp": ["Common.t.h"],
    "Core/Memory/TestMemory.cpp": [
        "Backmap.t.h",
        "Colormap.t.h",
        "DataCollector.t.h",
        "DeviceGraph.t.h",
        "SimulationSettings.t.h",
        "Storage.t.h",
        "// after the storage test, whose descriptors it takes",
        "HostData.t.h",
        "HostSnapshot.t.h",
    ],
    "Core/Modules/TestModules.cpp": ["Module.t.h", "OutputWorker.t.h"],
    "Core/Monitoring/TestMonitoring.cpp": [
        "DeviceTimeline.t.h",
        "FailureReport.t.h",
        "FlopCounter.t.h",
        "LoopStatistics.t.h",
        "RunSummary.t.h",
        "Stopwatch.t.h",
        "Watchdog.t.h",
    ],
    "Core/Monitoring/TestMonitoringMPI.cpp": ["FailureReportMpi.t.h"],
    "Core/Numerical/TestNumerical.cpp": [
        "BasisFunctions.t.h",
        "Eigenvalues.t.h",
        "Functions.t.h",
        "GaussianNucleation.t.h",
        "ODEInt.t.h",
        "PhiFunctions.t.h",
        "Projection.t.h",
        "Quadrature.t.h",
        "RegularizedYoffe.t.h",
        "Statistics.t.h",
        "TimeBasis.t.h",
    ],
    "Core/Parallel/TestParallel.cpp": [
        "PinTest.t.h",
        "Runtime/EventPool.t.h",
        "Runtime/HostActor.t.h",
        "Runtime/HostRuntime.t.h",
        "Runtime/StreamRuntime.t.h",
    ],
    "Core/Parallel/TestParallelMPI.cpp": [
        "MPI/Collectives.t.h",
        "MPI/ParallelFS.t.h",
        "MPI/ParallelStatistics.t.h",
        "MPI/Trace.t.h",
    ],
    "Core/TimeStepping/TestTimeStepping.cpp": [
        "<doctest/trompeloeil.hpp>",
        "Actor/AbstractTimeCluster.t.h",
        "Actor/ActorState.t.h",
        "Actor/ConcurrentClusters.t.h",
        "Actor/StepParams.t.h",
        "Actor/SyncPoints.t.h",
        "Clustering/ClusterHistogram.t.h",
        "Clustering/ClusterLadder.t.h",
        "Clustering/LTSWeights.t.h",
        "Clustering/LadderOptimizer.t.h",
        "Compute/ClusterClock.t.h",
        "Halo/GhostCluster.t.h",
        "Halo/HaloCheck.t.h",
        "Halo/TaskHaloTransport.t.h",
        "Layout/LtsSetup.t.h",
        "Plan/SuperStepRecorder.t.h",
        "Plan/TimeSteppingPlan.t.h",
    ],
    "Core/TimeStepping/TestTimeSteppingMPI.cpp": [
        "MPI/HaloCheck.t.h",
        "MPI/MeasuredCosts.t.h",
        "MPI/StagedMpiHaloTransport.t.h",
    ],
    f"{WP}/Physics/TestPhysics.cpp": [
        "AcousticMaterial.t.h",
        "AnisotropicMaterial.t.h",
        "Attenuation.t.h",
        "AttenuationFit.t.h",
        "ElasticMaterial.t.h",
        "FaceCoupling.t.h",
        "GodunovState.t.h",
        "ImpedanceLayout.t.h",
        "MaterialConfig.t.h",
        "MaterialInvariants.t.h",
        "PlaneWaveDispersion.t.h",
        "Quantities.t.h",
        "ViscoAcousticMaterial.t.h",
    ],
    f"{WP}/Solver/TestSolver.cpp": [
        "ConfigBoundary.t.h",
        "FlopCounting.t.h",
        ("AnelasticFold.t.h", "SEISSOL_KERNELS_LINEARCKANELASTIC"),
        ("STP.t.h", "SEISSOL_KERNELS_STP"),
    ],
    f"{WP}/Setup/TestSetup.cpp": ["BoundaryMappings.t.h"],
    f"{WP}/Output/TestOutput.cpp": [
        "Energies.t.h",
        "Receiver.t.h",
        "ReceiverWriter.t.h",
    ],
    f"{DR}/TestDynamicRupture.cpp": [
        "Misc.t.h",
        "Output/DataTypes.t.h",
        "Output/Geometry.t.h",
        "Output/GeometryPrimitives.t.h",
        "Output/OutputAux.t.h",
        "Output/PickpointSampling.t.h",
        "Output/Variables.t.h",
        "Physics/Dual.t.h",
        "Physics/RateAndStateCommon.t.h",
        "Physics/TPCommon.t.h",
        "Setup/AnisotropicImpedance.t.h",
        "Setup/PoroelasticImpedance.t.h",
        "Setup/ReadParameters.t.h",
        "Solver/AnisotropicSlipRate.t.h",
        "Solver/FrictionSolverCommon.t.h",
        "StressSources.t.h",
        "Typedefs.t.h",
    ],
    "Features/InitialConditions/TestInitialConditions.cpp": [
        "Scenarios.t.h",
        "Setup/ReadParameters.t.h",
    ],
    "Features/Plasticity/TestPlasticity.cpp": ["Plasticity.t.h"],
    "Features/SourceTerm/TestSourceTerm.cpp": [
        "FSRMReader.t.h",
        "PointSource.t.h",
        "PointSourceCluster.t.h",
        ("NRFReader.t.h", "USE_NETCDF"),
    ],
    "Features/TimeMirror/TestTimeMirror.cpp": [
        "InstantaneousTimeMirror.t.h",
        "Setup/ReadParameters.t.h",
    ],
    "Simulation/TestSimulation.cpp": [
        "Estimator.t.h",
        "Parameters/ModelParameters.t.h",
        "Parameters/OutputParameters.t.h",
        "Parameters/ParameterOverrides.t.h",
        "Preflight.t.h",
    ],
}


# the test executables: (name, ranks or None, gathering files)
def gathering_files(prefix, mpi=False):
    """The files that gather tests for the prefix `prefix`; with `mpi` the ones that run
    on several ranks, else the others."""
    return [
        path
        for path in AGGREGATORS
        if path.startswith(prefix) and path.endswith("MPI.cpp") == mpi
    ]


MODULES = [
    ("core", None, gathering_files("Core/")),
    ("wavepropagation", None, gathering_files(WP)),
    ("features", None, gathering_files("Features/")),
    ("simulation", None, gathering_files("Simulation/")),
    ("core-mpi", 4, gathering_files("", mpi=True)),
]

# the executable that the tests of the generated kernels go into
GENERATED_KERNEL_TESTS = ("seissol-test-kernel", "seissol-test-wavepropagation")

# (split, so that REUSE does not take the strings for the license of this file)
CPP_HEADER = (
    "// SPDX"
    "-FileCopyrightText: {year} SeisSol Group\n"
    "//\n"
    "// SPDX"
    "-License-Identifier: BSD-3-Clause\n"
    "// SPDX"
    "-LicenseComments: Full text under /LICENSE and /LICENSES/\n"
    "//\n"
    "// SPDX"
    "-FileContributor: Author lists in /AUTHORS and /CITATION.cff\n"
)

YEAR_RE = re.compile(r"SPDX-FileCopyrightText:\s*(\d{4})")


def target(path):
    """The path below tests/ that `path` has afterwards."""
    best = None
    for old, new in RULES:
        if path.startswith(old) and (best is None or len(old) > len(best[0])):
            best = (old, new)
    if best is None:
        return path
    return best[1] + path[len(best[0]) :]


def git(root, *args):
    """Runs git in the repository `root`; raises if it fails."""
    subprocess.run(["git", "-C", root, *args], check=True)


class Tests:
    """The tracked files of the unit tests (relative to tests/), and what the script does to
    them."""

    def __init__(self, root):
        self.root = root
        self.files = [
            path[len("tests/") :]
            for path in tracked_files(root, "tests")
            if not path.startswith(("tests/python/", "tests/verification/"))
        ]
        existing = set(self.files)
        self.removed = sorted(
            path
            for path in self.files
            if path.startswith(REMOVED)
            or (AGGREGATOR_RE.search(path) and path not in KEPT_AGGREGATORS)
        )
        self.moves = {}
        for path in self.files:
            if path in self.removed:
                continue
            new = target(path)
            if new != path:
                self.moves[path] = new
        targets = {}
        for old, new in self.moves.items():
            targets.setdefault(new, []).append(old)
        self.clashes = {
            new: olds
            for new, olds in targets.items()
            if len(olds) > 1 or (new in existing and new not in self.moves)
        }

    def new_path(self, path):
        """Where the file lies after the moves."""
        return self.moves.get(path, path)

    def resolve(self, includer, spelled):
        """The test file (relative to tests/) that `#include "spelled"` in `includer` names, or
        None (a file of src/, a generated or a system file)."""
        for candidate in (
            os.path.normpath(os.path.join(os.path.dirname(includer), spelled)),
            os.path.normpath(spelled),
        ):
            if candidate in self.files:
                return candidate
        return None

    def includes(self, path):
        """[(line index, spelled name, trailing comment)] of the quoted includes of `path`."""
        result = []
        with open(os.path.join(self.root, "tests", path), encoding="utf-8") as file:
            for index, line in enumerate(file):
                match = INCLUDE_RE.match(line)
                if match and match.group(2) == '"':
                    rest = line[match.end() :].strip()
                    result.append((index, match.group(3), rest))
        return result

    def old_aggregation(self):
        """Per test (new path): the trailing comment of its include in the old gathering files
        (e.g. an IWYU pragma), and the years of these files."""
        comments = {}
        years = {}
        for path in self.removed:
            if not AGGREGATOR_RE.search(path):
                continue
            with open(os.path.join(self.root, "tests", path), encoding="utf-8") as file:
                match = YEAR_RE.search(file.read())
            year = int(match.group(1)) if match else None
            for _, spelled, comment in self.includes(path):
                included = self.resolve(path, spelled)
                if included is None:
                    continue
                new = self.new_path(included)
                if comment and not comments.get(new):
                    comments[new] = comment
                else:
                    comments.setdefault(new, comment)
                if year is not None:
                    years.setdefault(new, []).append(year)
        return comments, years

    def unincluded(self):
        """The tests (new paths) that no gathering file includes."""
        gathered = set()
        for aggregator, entries in AGGREGATORS.items():
            for entry in entries:
                header = entry[0] if isinstance(entry, tuple) else entry
                if header.startswith(("//", "<")):
                    continue
                gathered.add(
                    os.path.normpath(os.path.join(os.path.dirname(aggregator), header))
                )
        gathered.add("Engine/Engine.t.h")
        # helpers of other tests (e.g. a harness), which these include themselves
        for path in self.files:
            if path in self.removed or not is_cpp(path):
                continue
            for _, spelled, _ in self.includes(path):
                included = self.resolve(path, spelled)
                if included is not None:
                    gathered.add(self.new_path(included))
        return sorted(
            self.new_path(path)
            for path in self.files
            if path.endswith(".t.h")
            and path not in self.removed
            and self.new_path(path) not in gathered
        )


def plan(root):
    """Prints the moves, the files that go, and what stands in the way of the moves."""
    tests = Tests(root)
    for old, new in sorted(tests.moves.items()):
        print(f"{old} -> {new}")
    for path in tests.removed:
        print(f"{path} -> (removed)")
    for new, olds in sorted(tests.clashes.items()):
        print(f"clash: {new} <- {', '.join(olds)}", file=sys.stderr)
    for path in tests.unincluded():
        print(f"not gathered: {path}", file=sys.stderr)
    print(f"{len(tests.moves)} files move, {len(tests.removed)} go", file=sys.stderr)


def rewrite_includes(tests):
    """Rewrites the includes among the tests for the moved files, and returns how many
    it changed."""
    count = 0
    for path in tests.files:
        if path in tests.removed or not is_cpp(path):
            continue
        new_includer = tests.new_path(path)
        changes = {}
        # (the moves leave the lines as they are)
        for index, spelled, _ in tests.old_includes[path]:
            included = tests.resolve(path, spelled)
            if included is None:
                continue
            new_target = tests.new_path(included)
            here = os.path.dirname(new_includer)
            # relative to the includer if it lies below its directory, else to tests/
            if here and new_target.startswith(here + "/"):
                new_spelled = os.path.relpath(new_target, here)
            else:
                new_spelled = new_target
            if new_spelled != spelled:
                changes[index] = (spelled, new_spelled)
        if not changes:
            continue
        full = os.path.join(tests.root, "tests", new_includer)
        with open(full, encoding="utf-8") as file:
            lines = file.readlines()
        for index, (spelled, new_spelled) in changes.items():
            lines[index] = lines[index].replace(f'"{spelled}"', f'"{new_spelled}"', 1)
            count += 1
        with open(full, "w", encoding="utf-8") as file:
            file.writelines(lines)
    return count


def write_aggregators(tests, comments, years):
    """Writes the files that gather the tests, with the comments and the years of the
    old ones."""
    for aggregator, entries in AGGREGATORS.items():
        directory = os.path.dirname(aggregator)
        found = [
            year
            for entry in entries
            if not (isinstance(entry, str) and entry.startswith(("//", "<")))
            for year in years.get(
                os.path.normpath(
                    os.path.join(
                        directory, entry[0] if isinstance(entry, tuple) else entry
                    )
                ),
                [],
            )
        ]
        lines = [CPP_HEADER.format(year=min(found) if found else 2026), "\n"]
        lines.append("#include <doctest.h>\n")
        system = [
            entry for entry in entries if isinstance(entry, str) and entry[0] == "<"
        ]
        for entry in system:
            lines.append(f"#include {entry}\n")
        lines.append("\n")
        guarded = []
        for entry in entries:
            if isinstance(entry, tuple):
                guarded.append(entry)
                continue
            if entry.startswith("<"):
                continue
            if entry.startswith("//"):
                lines.append(f"{entry}\n")
                continue
            header = os.path.normpath(os.path.join(directory, entry))
            comment = comments.get(header, "")
            lines.append(
                f'#include "{entry}"' + (f" {comment}" if comment else "") + "\n"
            )
        for header, macro in guarded:
            comment = comments.get(
                os.path.normpath(os.path.join(directory, header)), ""
            )
            lines.append(f"\n#ifdef {macro}\n")
            lines.append(
                f'#include "{header}"' + (f" {comment}" if comment else "") + "\n"
            )
            lines.append(f"#endif // {macro}\n")
        full = os.path.join(tests.root, "tests", aggregator)
        os.makedirs(os.path.dirname(full), exist_ok=True)
        with open(full, "w", encoding="utf-8") as file:
            file.writelines(lines)
        git(tests.root, "add", f"tests/{aggregator}")


def module_block():
    """The lines of CMake that add the modules of the tests."""
    lines = []
    for name, ranks, sources in MODULES:
        if ranks is None:
            lines.append(f"seissol_add_test_module({name}\n")
        else:
            lines.append(f"seissol_add_mpi_test_module({name} {ranks}\n")
        for source in sorted(sources):
            lines.append(f"    {source}\n")
        lines.append(")\n")
    return "".join(lines)


def update_cmake(tests):
    """Rewrites tests/CMakeLists.txt: the paths of the data files, and the new modules
    in place of the old ones."""
    path = os.path.join(tests.root, "tests", "CMakeLists.txt")
    with open(path, encoding="utf-8") as file:
        text = file.read()

    # the data files of the tests
    def data(match):
        return match.group(1) + target(match.group(2))

    text = re.sub(r"(\$\{CMAKE_CURRENT_SOURCE_DIR\}/)([\w./${}-]+)", data, text)

    # the test executables of the old gathering files go, the new ones come in place of the first
    removed = {path for path in tests.removed if AGGREGATOR_RE.search(path)}
    call = re.compile(r"^seissol_add(_mpi)?_test_module\(([^)]*)\)\n", re.M)
    first = None
    pieces = []
    last = 0
    for match in call.finditer(text):
        sources = [word for word in match.group(2).split() if word.endswith(".cpp")]
        if sources and all(source in removed for source in sources):
            if first is None:
                first = len("".join(pieces)) + match.start() - last
            pieces.append(text[last : match.start()])
            last = match.end()
    pieces.append(text[last:])
    text = "".join(pieces)
    if first is not None:
        text = text[:first] + module_block() + text[first:]
    text = text.replace(*GENERATED_KERNEL_TESTS)
    with open(path, "w", encoding="utf-8") as file:
        file.write(text)


def report_mentions(tests):
    """Prints where the repository still names the old directories of the tests, outside
    of tests/verification."""
    old_dirs = sorted(
        {path.split("/")[0] for path in tests.moves if "/" in path}
        | {path.split("/")[0] for path in tests.removed if "/" in path}
    )
    pattern = r"tests/\(" + r"\|".join(old_dirs) + r"\)\b"
    result = subprocess.run(
        [
            "git",
            "-C",
            tests.root,
            "grep",
            "-n",
            pattern,
            "--",
            ".",
            ":!tests/verification",
        ],
        capture_output=True,
        text=True,
    )
    if result.stdout:
        print("mentions of the old directories (to rewrite by hand):")
        print(result.stdout, end="")


def apply(root, keep_ungathered=False):
    """Moves the tests, rewrites what names them, and writes the files that gather them;
    ends the script if two files clash, or if no file gathers a test, unless
    `keep_ungathered`."""
    tests = Tests(root)
    if tests.clashes:
        for new, olds in sorted(tests.clashes.items()):
            print(f"clash: {new} <- {', '.join(olds)}", file=sys.stderr)
        raise SystemExit(1)
    unincluded = tests.unincluded()
    if unincluded:
        for path in unincluded:
            print(f"not gathered: {path}", file=sys.stderr)
        if not keep_ungathered:
            raise SystemExit(1)
        print(
            "(they move by the rules of their directories, but no file gathers them)",
            file=sys.stderr,
        )
    comments, years = tests.old_aggregation()
    # the includes as they are before the moves
    tests.old_includes = {
        path: tests.includes(path)
        for path in tests.files
        if path not in tests.removed and is_cpp(path)
    }
    print(f"moving {len(tests.moves)} files, removing {len(tests.removed)}")
    for old, new in sorted(tests.moves.items()):
        os.makedirs(os.path.join(root, "tests", os.path.dirname(new)), exist_ok=True)
        git(root, "mv", f"tests/{old}", f"tests/{new}")
    for path in tests.removed:
        git(root, "rm", "-q", f"tests/{path}")
    print(f"rewrote {rewrite_includes(tests)} includes")
    write_aggregators(tests, comments, years)
    update_cmake(tests)
    for dirpath, _, _ in sorted(os.walk(os.path.join(root, "tests")), reverse=True):
        if not os.listdir(dirpath):
            os.rmdir(dirpath)
    report_mentions(tests)
    print("next: scripts/ci/header.py --fix tests, then clang-format (pre-commit)")


def main():
    """Reads the command line and runs `plan` or `apply`."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("command", choices=("plan", "apply"))
    parser.add_argument(
        "--keep-ungathered",
        action="store_true",
        help="apply although no gathering file includes some tests (e.g. tests that only a branch "
        "has, to gather by hand afterwards)",
    )
    args = parser.parse_args()
    root = repo_root()
    if args.command == "plan":
        plan(root)
    else:
        apply(root, keep_ungathered=args.keep_ungathered)


if __name__ == "__main__":
    main()
