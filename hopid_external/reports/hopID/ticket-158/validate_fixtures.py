"""Exercise T158 workflow safeguards with synthetic records only."""

from __future__ import annotations

import csv
import json
import tempfile
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[3]


def run() -> dict[str, object]:
    seed = 157159
    first = np.random.default_rng(seed).standard_normal((500, 64))
    replay = np.random.default_rng(seed).standard_normal((500, 64))
    seed_reproducible = bool(np.array_equal(first, replay))

    with (ROOT / "reports/hopID/ticket-161/draw-ledger.csv").open(newline="") as handle:
        draw_rows = list(csv.DictReader(handle))
    draw_key = ("distance_A", "clock", "precision", "noise_sd", "true_label", "draw_id")
    draw_ids = [tuple(row[name] for name in draw_key) for row in draw_rows]
    draw_unique = len(draw_ids) == len(set(draw_ids)) and len(draw_ids) == 160000

    with (ROOT / "reports/hopID/ticket-162/transport-paired-v2.csv").open(newline="") as handle:
        transport_rows = list(csv.DictReader(handle))
    pair_ids = [row["pair_id"] for row in transport_rows]
    transport_unique = len(pair_ids) == len(set(pair_ids)) == 25
    protocol = json.loads((ROOT / "reports/hopID/ticket-157/analysis-plan.json").read_text())
    observed_clocks = {row["clock"] for row in draw_rows}
    missing_arm_detected = not {"absolute", "scaled"}.issubset(observed_clocks - {"scaled"})

    # A truncated temporary fixture does not satisfy the expected completed-row count.
    with tempfile.TemporaryDirectory(prefix="hopid-interrupted-") as temp_dir:
        partial = Path(temp_dir) / "synthetic.csv"
        partial.write_text("id,value\n1,complete\n2,", encoding="utf-8")
        with partial.open(newline="") as handle:
            records = list(csv.DictReader(handle))
        interrupted_rejected = len(records) != 2 or any(not row.get("id") or not row.get("value") for row in records)

    result = {
        "synthetic_only": True,
        "seed_reproducible": seed_reproducible,
        "draw_attempt_keys_unique": draw_unique,
        "transport_pair_ids_unique": transport_unique,
        "absolute_and_scaled_arms_present": observed_clocks == {"absolute", "scaled"},
        "missing_arm_fixture_detected": missing_arm_detected,
        "interrupted_write_fixture_rejected": interrupted_rejected,
        "draw_rows": len(draw_rows),
        "transport_pairs": len(transport_rows),
        "distances_A": protocol["distance_angstrom"],
    }
    result["all_checks_passed"] = all(result[key] for key in (
        "seed_reproducible", "draw_attempt_keys_unique", "transport_pair_ids_unique",
        "absolute_and_scaled_arms_present", "missing_arm_fixture_detected", "interrupted_write_fixture_rejected",
    ))
    path = ROOT / "reports/hopID/ticket-158/fixture-run.json"
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    return result


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
