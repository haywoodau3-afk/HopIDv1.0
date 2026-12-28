"""Package and replay HopID-S numerical evidence without publication material."""
from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import tempfile
import zipfile

from .structural_evaluation import Trial, summarize_trials, verify_evidence_archive, write_evidence_archive
from .structural_protocol import ProtocolConfig, read_payload
from .structural_study import ROOT
from .structural_watermark import load_structure
from .structural_validation import digest

REPORT = Path("reports/hopID/structural-watermark")


def package(destination: Path) -> None:
    files: dict[str, bytes] = {}
    def add(path: Path) -> None:
        relative = path.relative_to(ROOT)
        files[relative.as_posix()] = path.read_bytes()

    for path in (ROOT / "src/markgray/hopID").glob("structural_*.py"):
        add(path)
    for name in ("src/markgray/__init__.py", "src/markgray/hopID/__init__.py",
                 "scripts/hopID_reserve_structural.py", "pyproject.toml", "uv.lock"):
        add(ROOT / name)
    for path in (ROOT / REPORT).rglob("*"):
        if path.is_file() and path.suffix in (".json", ".jsonl", ".cif", ".pdb", ".md"):
            add(path)
    from .structural_panel import PANEL
    for relative in PANEL.values():
        add(ROOT / relative)
    write_evidence_archive(destination, files)


def replay(archive: Path) -> dict:
    verification = verify_evidence_archive(archive)
    with tempfile.TemporaryDirectory(prefix="hopid-s-replay-") as directory:
        root = Path(directory)
        with zipfile.ZipFile(archive) as source:
            source.extractall(root)  # Names and hashes have been checked above.
        reports = root / REPORT
        studies = sorted(reports.glob("**/development.json"))
        checked, rows = 0, 0
        for path in studies:
            report = json.loads(path.read_text())
            trials = [Trial(**{**r, "target": tuple(r["target"]), "observed": tuple(r["observed"])})
                      for r in report["trials"]]
            # JSON normalisation also compares list and tuple values consistently.
            if summarize_trials(trials) != report["aggregates"]:
                raise ValueError(f"aggregate mismatch in {path.relative_to(root)}")
            config = ProtocolConfig(**report["config"])
            key = bytes.fromhex(report["key_hex"])
            for name, panel in report["panel"].items():
                if digest((root / panel["source"]).read_bytes()) != panel["sha256"]:
                    raise ValueError(f"source mismatch: {name}")
            for row in report["results"]:
                rows += 1
                if row["status"] != "written":
                    continue
                marked = path.parent / "marked" / row["protein"] / row["method"] / (row["payload"] + ".cif")
                observed = read_payload(load_structure(marked), key, row["method"], len(row["target"]), config)
                expected = [t for t in trials if t.protein == row["protein"] and
                            t.method == row["method"] and t.challenge == "clean" and
                            t.control == "marked-correct-key" and t.target == tuple(row["target"])]
                if not any(t.observed == observed for t in expected):
                    raise ValueError(f"clean read mismatch: {marked.relative_to(root)}")
                checked += 1
        if not studies:
            raise ValueError("no study reports found")
    return {**verification, "studies": len(studies), "write_rows": rows,
            "clean_coordinate_reads": checked, "aggregate_replay": "matched"}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("pack", "replay"))
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    if args.command == "pack":
        package(args.archive)
    else:
        print(json.dumps(replay(args.archive), indent=2))


if __name__ == "__main__":
    main()
