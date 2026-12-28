"""Replay the implemented evidence scripts and record a separate hash ledger."""

from __future__ import annotations

import csv
import hashlib
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
OUT = Path(__file__).resolve().parent
RUNS = [
    ROOT / "ticket-175" / "analyze_1jzf_1jzg.py",
    ROOT / "ticket-180" / "compare_static_carriers.py",
    ROOT / "ticket-182" / "compare_kinetic_storage.py",
    ROOT / "ticket-183" / "compare_five_carriers.py",
    ROOT / "ticket-185" / "assess_ai_pairs.py",
    ROOT / "ticket-187" / "verify_source_records.py",
]
MANIFEST = ROOT / "ticket-184" / "pair-manifest.csv"


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    logs = OUT / "replay-logs"
    logs.mkdir(exist_ok=True)
    run_rows = []
    for script in RUNS:
        result = subprocess.run(
            [sys.executable, str(script)],
            cwd=ROOT.parents[1],
            check=False,
            capture_output=True,
            text=True,
        )
        (logs / f"{script.stem}.stdout.txt").write_text(result.stdout)
        (logs / f"{script.stem}.stderr.txt").write_text(result.stderr)
        run_rows.append({
            "script": str(script.relative_to(ROOT)),
            "exit_code": result.returncode,
            "stdout_sha256": digest(logs / f"{script.stem}.stdout.txt"),
            "stderr_sha256": digest(logs / f"{script.stem}.stderr.txt"),
        })
        if result.returncode != 0:
            raise RuntimeError(f"replay failed for {script}: {result.stderr}")
    with (OUT / "script-replay.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(run_rows[0]))
        writer.writeheader()
        writer.writerows(run_rows)

    with MANIFEST.open(newline="") as stream:
        pairs = list(csv.DictReader(stream))
    file_rows = []
    for pair in pairs:
        for file_field, hash_field, kind in (
            ("prediction_file", "prediction_sha256", "prediction"),
            ("reference_file", "reference_sha256", "reference"),
        ):
            path = ROOT / pair[file_field]
            actual = digest(path)
            file_rows.append({
                "pair_id": pair["pair_id"],
                "kind": kind,
                "file": pair[file_field],
                "expected_sha256": pair[hash_field],
                "observed_sha256": actual,
                "check": "pass" if actual == pair[hash_field] else "FAIL",
            })
            if actual != pair[hash_field]:
                raise AssertionError(f"{pair['pair_id']}: checksum mismatch for {path}")

    output_files = [
        ROOT / "ticket-175" / "pair-metrics.csv",
        ROOT / "ticket-180" / "static-carrier-results.csv",
        ROOT / "ticket-182" / "kinetic-storage-results.csv",
        ROOT / "ticket-182" / "kinetic-storage-timing.csv",
        ROOT / "ticket-183" / "carrier-arms.csv",
        ROOT / "ticket-185" / "ai-pair-metrics.csv",
        ROOT / "ticket-187" / "record-verification.csv",
    ]
    for path in output_files:
        file_rows.append({
            "pair_id": "",
            "kind": "replayed_output; timing varies where present",
            "file": str(path.relative_to(ROOT)),
            "expected_sha256": "not frozen",
            "observed_sha256": digest(path),
            "check": "generated",
        })
    with (OUT / "artifact-hashes.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(file_rows[0]))
        writer.writeheader()
        writer.writerows(file_rows)
    print(f"replayed {len(RUNS)} scripts; checked {len(pairs)} source/reference pairs")


if __name__ == "__main__":
    main()
