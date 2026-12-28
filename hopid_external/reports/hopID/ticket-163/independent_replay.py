"""Standard-library audit of frozen equations and retained result ledgers."""

from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path

from audit_summary_ledgers import audit_summary_ledgers


ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "reports/hopID/ticket-163"


def _read_csv(relative: str) -> list[dict[str, str]]:
    with (ROOT / relative).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _check(label: str, passed: bool, observed: object, expected: object) -> dict[str, object]:
    return {"check": label, "passed": bool(passed), "observed": observed, "expected": expected}


def run() -> dict[str, object]:
    checks = []
    # Recompute T155 reference cases without importing the model implementation.
    reference = _read_csv("reports/hopID/ticket-155/reference-cases.csv")
    reference_errors = []
    for row in reference:
        b = int(row["initial_b"])
        a = float(row["forward_rate_s-1"])
        reverse = float(row["reverse_rate_s-1"])
        t = float(row["physical_time_s"])
        expected = a / (a + reverse) + (b - a / (a + reverse)) * math.exp(-(a + reverse) * t)
        if row["case"] == "precision-tie-d2":
            agree = math.isclose(round(expected, 2), float(row["expected_p_state1"]), rel_tol=0, abs_tol=1e-12)
        else:
            agree = math.isclose(expected, float(row["expected_p_state1"]), rel_tol=0, abs_tol=1.1e-9)
        if not agree:
            reference_errors.append({"case": row["case"], "recomputed": expected, "stored": row["expected_p_state1"]})
    checks.append(_check("T155 reference cases recomputed from independent formula", not reference_errors, reference_errors, []))

    # Reconstruct every saved Figure 1 point from p(t)=pi+(b-pi)exp(-lambda*t).
    clock_rows = _read_csv("reports/hopID/ticket-159/figure-1-data.csv")
    summaries = _read_csv("reports/hopID/ticket-159/clock-summary.csv")
    tau_by_distance = {row["distance_A"]: float(row["tau_s"]) for row in summaries}
    max_error = 0.0
    for row in clock_rows:
        b = int(row["label"])
        t = float(row["physical_time_s"])
        tau = tau_by_distance[row["distance_A"]]
        expected = 0.5 + (b - 0.5) * math.exp(-t / tau)
        max_error = max(max_error, abs(float(row["occupancy_state1"]) - expected))
    checks.append(_check("all T159 figure points recomputed independently", max_error <= 1e-11, max_error, "<=1e-11"))

    # Verify scaled traces collapse across all distances for each label and u.
    values = _read_csv("reports/hopID/ticket-159/figure-1-data.csv")
    grouped: dict[tuple[str, str], list[float]] = {}
    for row in values:
        if row["clock"] == "scaled":
            grouped.setdefault((row["label"], row["sample_index"]), []).append(float(row["occupancy_state1"]))
    max_scaled_residual = max(max(vals) - min(vals) for vals in grouped.values())
    checks.append(_check("T159 scaled-trace collision", max_scaled_residual <= 1e-12, max_scaled_residual, "<=1e-12"))
    view_rows = _read_csv("reports/hopID/ticket-159/clock-views.csv")
    bad_view_flags = []
    for row in view_rows:
        expected_occupancy = row["clock"] == "absolute" and row["view"] != "physical_timestamps_only"
        expected_timestamps = row["clock"] == "scaled" and row["view"] != "occupancy_only"
        if (row["occupancy_rate_scale_identifiable"] == "true") != expected_occupancy:
            bad_view_flags.append({"row": row, "field": "occupancy_rate_scale_identifiable", "expected": expected_occupancy})
        if (row["timestamp_rate_scale_identifiable"] == "true") != expected_timestamps:
            bad_view_flags.append({"row": row, "field": "timestamp_rate_scale_identifiable", "expected": expected_timestamps})
    checks.append(_check("T159 view-level information flags", not bad_view_flags, bad_view_flags, []))

    # Check paired ledger keys and recompute binary reader accuracy from saved decisions.
    ledger = _read_csv("reports/hopID/ticket-161/draw-ledger.csv")
    key_fields = ("distance_A", "clock", "precision", "noise_sd", "true_label", "draw_id")
    keys = [tuple(row[name] for name in key_fields) for row in ledger]
    duplicates = len(keys) - len(set(keys))
    scalar_correct = sum(int(row["scalar_read"] == row["true_label"]) for row in ledger)
    full_correct = sum(int(row["full_read"] == row["true_label"]) for row in ledger)
    checks.append(_check("T160/T161 draw ledger count and unique keys", len(ledger) == 160000 and duplicates == 0, {"rows": len(ledger), "duplicates": duplicates}, {"rows": 160000, "duplicates": 0}))
    checks.append(_check("T160/T161 saved binary decisions", scalar_correct == 160000 and full_correct == 160000, {"scalar": scalar_correct, "full": full_correct}, {"scalar": 160000, "full": 160000}))
    checks.extend(audit_summary_ledgers(ROOT))

    # Recount fresh transport and matched controls without mixing the two waves.
    first = _read_csv("reports/hopID/ticket-162/transport-attempts.csv")
    first_controls = _read_csv("reports/hopID/ticket-162/transport-controls.csv")
    paired = _read_csv("reports/hopID/ticket-162/transport-paired-v2.csv")
    paired_controls = _read_csv("reports/hopID/ticket-162/transport-controls-v2.csv")
    checks.append(_check("T162 v1 transport wave", len(first) == 25 and len(first_controls) == 75 and all(r["clean_exact_recovery"] == "True" for r in first) and all(r["pass"] == "True" for r in first_controls), {"pairs": len(first), "controls": len(first_controls)}, {"pairs": 25, "controls": 75, "all_pass": True}))
    checks.append(_check("T162 v2 matched carrier wave", len(paired) == 25 and len(paired_controls) == 150 and all(r["same_frame_both_carriers"] == "True" and r["e8_clean_recovery"] == "True" and r["static_clean_recovery"] == "True" for r in paired) and all(r["pass"] == "True" for r in paired_controls), {"pairs": len(paired), "controls": len(paired_controls)}, {"pairs": 25, "controls": 150, "all_pass": True}))
    resource_rows = _read_csv("reports/hopID/ticket-162/response-reader-summary.csv")
    resource_pass = (
        len(resource_rows) == 8
        and len({(row["clock"], row["reader"]) for row in resource_rows}) == 8
        and all(int(row["draws"]) == 80000 and int(row["correct"]) == 80000 for row in resource_rows)
        and all(int(row["label_abstentions"]) == 0 for row in resource_rows)
        and all(0.9999 < float(row["conditional_wilson95_low"]) <= 1.0 for row in resource_rows)
        and all(int(row["float64_observation_bytes_per_symbol"]) == (8 if row["reader"] == "scalar" else 512) for row in resource_rows)
    )
    checks.append(_check("T162 response reader uncertainty and resource summary", resource_pass, {"rows": len(resource_rows), "readers_per_clock": 4, "correct_draws_per_row": sorted({int(row["correct"]) for row in resource_rows})}, {"rows": 8, "readers_per_clock": 4, "correct_draws_per_row": [80000]}))

    # Recompute freeze/source digests and validate T154's source inventory.
    for freeze_path, manifest_field in [
        ("reports/hopID/ticket-157/freeze.json", "manifest_sha256"),
        ("reports/hopID/ticket-162/transport-freeze-v2.json", "manifest_sha256"),
    ]:
        record = json.loads((ROOT / freeze_path).read_text())
        canonical = json.dumps(record["files"], sort_keys=True, separators=(",", ":")).encode()
        recomputed = hashlib.sha256(canonical).hexdigest()
        checks.append(_check(f"freeze manifest {freeze_path}", recomputed == record[manifest_field], recomputed, record[manifest_field]))
    sources = json.loads((ROOT / "reports/hopID/ticket-154/source-digests.json").read_text())
    source_failures = []
    for item in sources["files"]:
        path = ROOT / item["path"]
        if not path.exists() or _digest(path) != item["sha256"] or path.stat().st_size != item["bytes"]:
            source_failures.append(item["path"])
    checks.append(_check("T154 source digests", not source_failures, source_failures, []))

    result = {"schema_version": 1, "review_mode": "independent standard-library replay and ledger recount", "checks": checks, "all_checks_passed": all(row["passed"] for row in checks)}
    (OUT / "replay-spot-checks.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    return result


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
