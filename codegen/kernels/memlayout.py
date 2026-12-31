# SPDX-FileCopyrightText: 2016 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause
# SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
#
# SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
# SPDX-FileContributor: Carsten Uphoff

"""Finds the file with the memory layouts of the matrices, i.e. which of them are stored
sparse."""

import os
import re

from kernels.basis import NAMES as BASES


class Candidate(object):
    """Measures if a memory layout is suitable for a build configuration.

    If a build configuration
    shares an attribute with a Candidate, the Candidate
    gets a higher score.
    The scoring system is chosen such that the best
    Candidate is unique (i.e. 2**Importance).

    A layout names matrices by the sparsity they have in one basis, so one
    that names a basis is taken over every one that does not, and never for
    another basis; one that names none is made for the Dubiner basis, but is
    taken for another one where nothing else fits.
    """

    IMPORTANCE = {
        "precision": 1,
        "equations": 2,
        "order": 3,
        "pe": 4,
        "gemmgen": 5,
        "multipleSimulations": 6,
        "basis": 7,
    }

    def __init__(self, atts):
        self.atts = atts

    def score(self, reqs):
        """How well the file fits the wanted properties: zero if one of its own differs
        from them, and otherwise the higher, the more it shares with them."""
        sc = 0
        for key, val in reqs.items():
            if key in self.atts:
                if val == self.atts[key] or (
                    key == "gemmgen" and self.atts[key] in val
                ):
                    sc += 2 ** self.IMPORTANCE[key]
                else:  # requirement not satisifed
                    return 0
        return sc

    def __repr__(self):
        return repr(self.atts)


def findCandidates(search_path):
    """Determine Candidate attributes from file name."""

    # for now, keep a small subset of possible (old) archs here
    pes = [
        "noarch",
        "wsm",
        "snb",
        "knc",
        "hsw",
        "knl",
        "skx",
        "thunderx2t99",
        "a64fx",
    ]
    gemmgen = ["pspamm", "libxsmm", "tensorforge"]

    candidates = dict()
    for c in os.listdir(search_path):
        name, ext = os.path.splitext(c)
        atts = dict()
        for att in name.split("_"):
            multipleSimulations = re.match("ms([0-9]+)", att)
            order = re.match("O([0-9]+)", att)
            if multipleSimulations:
                atts["multipleSimulations"] = int(multipleSimulations.group(1))
            elif order:
                atts["order"] = int(order.group(1))
            elif att.lower() in ["s", "d", "f32", "f64"]:
                atts["precision"] = att.lower()
            elif att.lower() in pes:
                atts["pe"] = att.lower()
            elif att.lower() in gemmgen:
                atts["gemmgen"] = att.lower()
            elif att.lower() in BASES:
                atts["basis"] = att.lower()
            else:
                atts["equations"] = att
        candidates[c] = Candidate(atts)
    return candidates


def guessMemoryLayout(env):
    """The path of the file in codegen/config that fits the configuration best; dense
    matrices if none fits."""
    script_dir = os.path.dirname(os.path.abspath(__file__))

    # look at the CPU or GPU configs; dependent on the considered target
    subfolder = "gpu" if "gpu" in env["targets"] else "cpu"
    path = os.path.join(script_dir, "..", "config", subfolder)

    values = {
        "precision": env["precision"].lower(),
        "equations": env["equations"].lower(),
        "order": int(env["order"]),
        "pe": env["arch"].lower(),
        "multipleSimulations": int(env["multipleSimulations"]),
        "gemmgen": set(gg.lower() for gg in env["gemmgen"]),
        "basis": env.get("basis", BASES[0]).lower(),
    }

    candidates = findCandidates(search_path=path)
    bestFit = max(candidates.keys(), key=lambda key: candidates[key].score(values))
    bestScore = candidates[bestFit].score(values)

    if bestScore == 0:
        print(
            "WARNING: No suitable memory layout found."
            + "(Will fall back to all dense.)"
        )
        bestFit = "dense.xml"
    print("Using memory layout {}".format(bestFit))
    return os.path.join(path, bestFit)


def resolveMemoryLayout(memLayout, targets):
    """The path of the file that the user asks for. The name may be a path, or relative
    to codegen/config or to its folder for the target."""
    script_dir = os.path.dirname(os.path.abspath(__file__))
    config_root = os.path.normpath(os.path.join(script_dir, "..", "config"))
    subfolder = "gpu" if "gpu" in targets else "cpu"
    config_dir = os.path.join(config_root, subfolder)

    if os.path.isabs(memLayout):
        if os.path.isfile(memLayout):
            resolved_mem_layout = memLayout
        else:
            # CMake FILEPATH cache values can become absolute paths in the build tree.
            # Recover by using the basename in the active target config folder.
            resolved_mem_layout = os.path.join(config_dir, os.path.basename(memLayout))
    elif os.path.isfile(memLayout):
        resolved_mem_layout = memLayout
    else:
        # Keep supporting values relative to codegen/config, e.g. "cpu/dense.xml".
        path_from_config_root = os.path.join(config_root, memLayout)
        if os.path.isfile(path_from_config_root):
            resolved_mem_layout = path_from_config_root
        else:
            resolved_mem_layout = os.path.join(config_dir, memLayout)

    if not os.path.isfile(resolved_mem_layout):
        raise FileNotFoundError(
            f"Could not find memory layout '{memLayout}' for target "
            f"'{subfolder}'. Tried '{resolved_mem_layout}'."
        )

    resolved_abs = os.path.abspath(resolved_mem_layout)
    config_abs = os.path.abspath(config_root)
    target_abs = os.path.abspath(config_dir)

    if os.path.commonpath([resolved_abs, target_abs]) == target_abs:
        print(
            "Using the pre-defined memory layout config file "
            f"{os.path.basename(resolved_mem_layout)} ({subfolder})"
        )
    elif os.path.commonpath([resolved_abs, config_abs]) == config_abs:
        relative_name = os.path.relpath(resolved_abs, config_abs)
        print(f"Using the pre-defined memory layout config file {relative_name}")
    else:
        print(f"Using the memory layout config file {resolved_mem_layout}")

    return resolved_mem_layout
