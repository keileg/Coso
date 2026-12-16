"""Run-configuration snapshot shared by the Coso runscripts.

``save_run_config`` writes ``<folder>/run_config.json``, which
``analyze_time_stepping.py`` reads. ``code_versions`` records the git state of the code
a run used.
"""

import json
import subprocess
from pathlib import Path

import numpy as np


def _json_default(obj):
    """Best-effort fallback encoder for values json.dump can't handle natively.

    Used for dumping run configuration (which mixes plain Python/numpy values with
    porepy dataclass-like objects such as SolidConstants) for later reference. Never
    raises: anything not otherwise handled falls back to its repr string, so this can
    always be used safely without risking losing the whole dump over one odd value.
    """
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return float(obj)
    if isinstance(obj, Path):
        return str(obj)
    if callable(obj):
        return repr(obj)
    if hasattr(obj, "__dict__"):
        return vars(obj)
    try:
        return repr(obj)
    except Exception:
        return f"<unrepresentable {type(obj).__name__}>"


def save_run_config(folder_name: str, **config) -> None:
    """Dump a best-effort JSON snapshot of a run's configuration for later reference.

    Not a faithful reconstruction recipe (some values, e.g. callables, only survive
    as their repr), but enough to see at a glance what parameters, schedule, and
    material values a given output folder corresponds to.
    """
    path = Path(folder_name) / "run_config.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as f:
        json.dump(config, f, indent=2, default=_json_default)


def _git(directory: Path, *args: str) -> str | None:
    try:
        out = subprocess.run(
            ["git", "-C", str(directory), *args],
            capture_output=True,
            text=True,
            check=True,
            timeout=10,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    return out.stdout.strip()


def code_versions(**directories: Path) -> dict[str, dict | None]:
    """Git commit, branch and dirty flag of the checkout in each directory.

    An entry is None where the directory is not a git checkout (e.g. an installed
    package), so a missing record is visible rather than silent.

    """
    versions: dict[str, dict | None] = {}
    for name, directory in directories.items():
        commit = _git(Path(directory), "rev-parse", "HEAD")
        if commit is None:
            versions[name] = None
            continue
        versions[name] = {
            "commit": commit,
            "branch": _git(Path(directory), "branch", "--show-current"),
            "dirty": bool(_git(Path(directory), "status", "--porcelain")),
        }
    return versions
