"""Record reproducibility metadata for structural study reports."""
from __future__ import annotations

from collections import Counter
import hashlib
from pathlib import Path
import platform
import subprocess
import sys
import time

import numpy as np
import scipy


ROOT = Path(__file__).resolve().parents[3]


def file_digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _git(root: Path, *arguments: str) -> str | None:
    try:
        result = subprocess.run(
            ["git", "-C", str(root), *arguments], capture_output=True, text=True,
            check=False, timeout=10,
        )
    except (OSError, subprocess.TimeoutExpired):
        return None
    return result.stdout.strip() if result.returncode == 0 else None


def _peak_memory() -> dict:
    try:
        import resource
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    except (ImportError, OSError, ValueError):
        return {"bytes": None, "scope": "process lifetime", "status": "unavailable"}
    if sys.platform == "darwin":
        peak_bytes = int(peak)
    elif sys.platform.startswith("linux"):
        peak_bytes = int(peak * 1024)
    else:
        return {"bytes": None, "scope": "process lifetime", "status": "unknown platform units"}
    return {"bytes": peak_bytes, "scope": "process lifetime", "status": "measured"}


def status_counts(rows, field: str = "status") -> dict[str, int]:
    """Count every recorded outcome, including unsuccessful attempts."""
    return dict(sorted(Counter(str(row.get(field, "missing")) for row in rows).items()))


def report_provenance(root: Path, panel: dict[str, str], started: float, *,
                      seeds: dict, outcomes: dict) -> dict:
    """Record inputs and process resources without altering scientific results.

    The memory high-water mark covers this process's lifetime and excludes
    subprocesses. File hashes capture uncommitted code as well as committed code.
    """
    root = Path(root)
    code = sorted((root / "src/markgray/hopID").glob("structural_*.py"))
    code_names = [str(path.relative_to(root)) for path in code]
    lock = root / "uv.lock"
    project = root / "pyproject.toml"
    source_hashes = {name: {"path": relative, "sha256": file_digest(root / relative)}
                     for name, relative in sorted(panel.items())}
    status = _git(root, "status", "--porcelain", "--untracked-files=all", "--", *code_names)
    return {
        "code_revision": _git(root, "rev-parse", "HEAD"),
        "structural_code_status": status,
        "structural_code_sha256": {str(path.relative_to(root)): file_digest(path) for path in code},
        "dependency_lock_sha256": file_digest(lock) if lock.is_file() else None,
        "project_sha256": file_digest(project) if project.is_file() else None,
        "sources": source_hashes,
        "seeds": seeds,
        "elapsed_seconds": time.monotonic() - started,
        "peak_memory": _peak_memory(),
        "environment": {"python": platform.python_version(), "numpy": np.__version__,
                        "scipy": scipy.__version__, "platform": platform.platform()},
        "outcomes": outcomes,
    }
