#!/usr/bin/env python3
"""Run the frozen E8 runner against the ticket's canonical PDB input."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parent
RUNNER_PATH = PROJECT_ROOT / "experiments/hopID/ticket-37/run_e8.py"
CANONICAL_HOST = PROJECT_ROOT.parent / "evidence/1hrc.pdb"
RUNNER_HOST = PROJECT_ROOT / "experiments/hopID/ticket-37/inputs/1hrc.pdb"

sys.path.insert(0, str(PROJECT_ROOT / "src"))
spec = importlib.util.spec_from_file_location("hopid_archived_e8_runner", RUNNER_PATH)
if spec is None or spec.loader is None:
    raise RuntimeError(f"cannot load archived E8 runner at {RUNNER_PATH}")
runner = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = runner
spec.loader.exec_module(runner)
if not CANONICAL_HOST.is_file():
    raise FileNotFoundError(f"canonical E8 host is missing: {CANONICAL_HOST}")
RUNNER_HOST.parent.mkdir(parents=True, exist_ok=True)
if RUNNER_HOST.is_symlink():
    if RUNNER_HOST.resolve() != CANONICAL_HOST.resolve():
        raise FileExistsError(f"replay input symlink points elsewhere: {RUNNER_HOST}")
elif RUNNER_HOST.exists():
    raise FileExistsError(f"replay input path already exists and is not the managed symlink: {RUNNER_HOST}")
else:
    RUNNER_HOST.symlink_to(CANONICAL_HOST)
runner.HOST = RUNNER_HOST
try:
    runner.main()
finally:
    if RUNNER_HOST.is_symlink() and RUNNER_HOST.resolve() == CANONICAL_HOST.resolve():
        RUNNER_HOST.unlink()
    try:
        RUNNER_HOST.parent.rmdir()
    except OSError:
        pass
