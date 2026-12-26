# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause

"""Load the `scripts/ci/` scripts (they're not a package; hyphen-free names)."""

import importlib.util
import subprocess
import sys
from pathlib import Path

SEISSOL_ROOT = Path(__file__).resolve().parents[3]
_CI = SEISSOL_ROOT / "scripts" / "ci"


def _load(name):
    spec = importlib.util.spec_from_file_location(name, _CI / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod  # allow re-import in other test files
    spec.loader.exec_module(mod)
    return mod


def make_repository(path, files):
    """A git repository at `path` with `files` ({relative path: text}), all of them tracked."""
    for name, text in files.items():
        file = path / name
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_text(text, encoding="utf-8")
    subprocess.run(["git", "init", "-q", str(path)], check=True)
    subprocess.run(["git", "-C", str(path), "add", "."], check=True)
    return str(path)
