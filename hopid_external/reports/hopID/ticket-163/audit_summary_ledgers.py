"""Independently reconstruct paired, sensitivity, figure, and cost summaries."""

from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path


def _read(root: Path, relative: str) -> list[dict[str, str]]:
    with (root / relative).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _groups(rows: list[dict[str, str]], fields: tuple[str, ...]) -> dict[tuple[str, ...], list[dict[str, str]]]:
    result: dict[tuple[str, ...], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        result[tuple(row[name] for name in fields)].append(row)
    return result


def _wilson(successes: int, count: int) -> tuple[float, float]:
    if not count:
        return math.nan, math.nan
    z = 1.959963984540054
    p = successes / count
    denominator = 1 + z * z / count
    centre = (p + z * z / (2 * count)) / denominator
    half = z * math.sqrt((p * (1 - p) + z * z / (4 * count)) / count) / denominator
    return centre - half, centre + half


def _same(observed: str, expected: int | float | None, tolerance: float = 5.1e-8) -> bool:
    if expected is None:
        return observed == ""
    if isinstance(expected, int):
        return int(observed) == expected
    return math.isclose(float(observed), expected, rel_tol=0.0, abs_tol=tolerance)


def _summary_key(row: dict[str, str], fields: tuple[str, ...]) -> tuple[str, ...]:
    return tuple(row["label"] if name == "true_label" else row[name] for name in fields)


def _check(label: str, errors: list[object], observed: object, expected: object) -> dict[str, object]:
    return {"check": label, "passed": not errors, "observed": observed, "expected": expected, "errors": errors[:3]}


def audit_summary_ledgers(root: Path) -> list[dict[str, object]]:
    cell_fields = ("distance_A", "clock", "precision", "noise_sd", "true_label")
    ledger = _read(root, "reports/hopID/ticket-161/draw-ledger.csv")
    ledger_groups = _groups(ledger, cell_fields)
    errors: list[object] = []

    # Reconstruct every matched scalar/full discordance cell from predictions.
    paired = _read(root, "reports/hopID/ticket-160/reader-pairs.csv")
    paired_groups = _groups(paired, cell_fields)
    discordance = _read(root, "reports/hopID/ticket-160/discordance.csv")
    for summary in discordance:
        group = paired_groups.get(_summary_key(summary, cell_fields), [])
        truth = summary["label"]
        scalar_ok = [row["scalar_read"] == truth for row in group]
        full_ok = [row["full_read"] == truth for row in group]
        expected = {
            "draws": len(group),
            "scalar_only_correct": sum(s and not f for s, f in zip(scalar_ok, full_ok, strict=True)),
            "full_only_correct": sum(f and not s for s, f in zip(scalar_ok, full_ok, strict=True)),
            "both_correct": sum(s and f for s, f in zip(scalar_ok, full_ok, strict=True)),
        }
        expected["both_incorrect_or_abstain"] = len(group) - expected["scalar_only_correct"] - expected["full_only_correct"] - expected["both_correct"]
        if any(not _same(summary[field], value) for field, value in expected.items()):
            errors.append({"key": summary, "expected": expected})
    paired_check = _check("T160 paired discordance recomputed from reader rows", errors, {"cells": len(discordance), "errors": len(errors)}, {"cells": 320, "errors": 0})

    # Rebuild each T161 accuracy, coverage, interval, rate-grid and paired field.
    distance_index = {"4": 0, "5": 1, "6": 2, "8": 3, "10": 4}
    sensitivity = _read(root, "reports/hopID/ticket-161/sensitivity-grid.csv")
    errors = []
    for summary in sensitivity:
        group = ledger_groups.get(_summary_key(summary, cell_fields), [])
        truth = summary["label"]
        count = len(group)
        scalar_covered = [row["scalar_read"] != "" for row in group]
        full_covered = [row["full_read"] != "" for row in group]
        scalar_ok = [row["scalar_read"] == truth for row in group]
        full_ok = [row["full_read"] == truth for row in group]
        scalar_n, full_n = sum(scalar_covered), sum(full_covered)
        scalar_correct = sum(ok and covered for ok, covered in zip(scalar_ok, scalar_covered, strict=True))
        full_correct = sum(ok and covered for ok, covered in zip(full_ok, full_covered, strict=True))
        scalar_ci = _wilson(scalar_correct, scalar_n) if scalar_n and float(summary["noise_sd"]) else (math.nan, math.nan)
        full_ci = _wilson(full_correct, full_n) if full_n and float(summary["noise_sd"]) else (math.nan, math.nan)
        target_class = distance_index[summary["distance_A"]] + (5 if int(truth) else 0)
        expected = {
            "draws": count,
            "scalar_correct": scalar_correct,
            "full_correct": full_correct,
            "scalar_abstentions": count - scalar_n,
            "full_abstentions": count - full_n,
            "scalar_accuracy_all_draws": scalar_correct / count,
            "full_accuracy_all_draws": full_correct / count,
            "scalar_coverage": scalar_n / count,
            "full_coverage": full_n / count,
            "scalar_conditional_wilson95_low": scalar_ci[0] if math.isfinite(scalar_ci[0]) else None,
            "scalar_conditional_wilson95_high": scalar_ci[1] if math.isfinite(scalar_ci[1]) else None,
            "full_conditional_wilson95_low": full_ci[0] if math.isfinite(full_ci[0]) else None,
            "full_conditional_wilson95_high": full_ci[1] if math.isfinite(full_ci[1]) else None,
            "scalar_rate_correct_unique": sum(row["scalar_joint_rate_prediction"] != "" and int(row["scalar_joint_rate_prediction"]) == target_class for row in group),
            "full_rate_correct_unique": sum(row["full_joint_rate_prediction"] != "" and int(row["full_joint_rate_prediction"]) == target_class for row in group),
            "scalar_rate_ties": sum(int(row["scalar_rate_tie_count"]) > 1 for row in group),
            "full_rate_ties": sum(int(row["full_rate_tie_count"]) > 1 for row in group),
            "paired_scalar_only_correct": sum(s and not f for s, f in zip(scalar_ok, full_ok, strict=True)),
            "paired_full_only_correct": sum(f and not s for s, f in zip(scalar_ok, full_ok, strict=True)),
        }
        for field, value in expected.items():
            if not _same(summary[field], value):
                errors.append({"key": _summary_key(summary, cell_fields), "field": field, "expected": value, "observed": summary[field]})
    sensitivity_check = _check("T161 sensitivity cells and conditional intervals reconstructed from draws", errors, {"cells": len(sensitivity), "errors": len(errors)}, {"cells": 320, "errors": 0})

    # Rebuild template and one-factor summary tables.
    templates = _read(root, "reports/hopID/ticket-160/template-pairs.csv")
    template_groups = _groups(templates, cell_fields)
    errors = []
    for summary in _read(root, "reports/hopID/ticket-160/template-summary.csv"):
        group = template_groups.get(_summary_key(summary, cell_fields), [])
        count = len(group)
        fixed_correct = sum(int(row["fixed_template_correct"]) for row in group)
        aware_correct = sum(int(row["rate_aware_correct"]) for row in group)
        expected = {
            "draws": count,
            "fixed_template_correct": fixed_correct,
            "fixed_template_ties": sum(int(row["fixed_template_tie_count"]) > 1 for row in group),
            "rate_aware_correct": aware_correct,
            "rate_aware_label_ties": sum(row["rate_aware_read"] == "" for row in group),
            "rate_aware_distance_ties": sum(int(row["rate_aware_distance_tie_count"]) > 1 for row in group),
            "fixed_template_accuracy": fixed_correct / count,
            "rate_aware_accuracy": aware_correct / count,
        }
        if any(not _same(summary[field], value) for field, value in expected.items()):
            errors.append({"key": summary, "expected": expected})
    template_check = _check("T160 template summaries reconstructed from paired template rows", errors, {"cells": len(template_groups), "errors": len(errors)}, {"cells": 320, "errors": 0})

    factors = _read(root, "reports/hopID/ticket-161/factor-controls.csv")
    errors = []
    for summary in factors:
        group = [row for row in ledger if all(row[name] == summary[name] for name in ("distance_A", "clock", "precision", "noise_sd"))]
        expected = {
            "draws": len(group),
            "scalar_correct": sum(row["scalar_read"] == row["true_label"] for row in group),
            "full_correct": sum(row["full_read"] == row["true_label"] for row in group),
            "scalar_abstentions": sum(row["scalar_read"] == "" for row in group),
            "full_abstentions": sum(row["full_read"] == "" for row in group),
            "scalar_rate_correct_unique": sum(row["scalar_joint_rate_prediction"] != "" and int(row["scalar_joint_rate_prediction"]) == distance_index[row["distance_A"]] + (5 if int(row["true_label"]) else 0) for row in group),
            "full_rate_correct_unique": sum(row["full_joint_rate_prediction"] != "" and int(row["full_joint_rate_prediction"]) == distance_index[row["distance_A"]] + (5 if int(row["true_label"]) else 0) for row in group),
            "scalar_rate_ties": sum(int(row["scalar_rate_tie_count"]) > 1 for row in group),
            "full_rate_ties": sum(int(row["full_rate_tie_count"]) > 1 for row in group),
        }
        if any(not _same(summary[field], value) for field, value in expected.items()):
            errors.append({"control": (summary["control_type"], summary["level"]), "expected": expected})
    factor_check = _check("T161 one-factor controls reconstructed from draw ledger", errors, {"rows": len(factors), "errors": len(errors)}, {"rows": 16, "errors": 0})

    # Verify figures are faithful projections of their source summary tables.
    sensitivity_by_key = {_summary_key(row, cell_fields): row for row in sensitivity}
    figure_2a = _read(root, "reports/hopID/ticket-160/figure-2a-data.csv")
    errors = []
    for row in figure_2a:
        source = sensitivity_by_key.get(_summary_key(row, cell_fields))
        if source is None or any(row[out] != source[src] for out, src in (
            ("scalar_accuracy", "scalar_accuracy_all_draws"),
            ("full_accuracy", "full_accuracy_all_draws"),
            ("scalar_coverage", "scalar_coverage"),
            ("full_coverage", "full_coverage"),
        )):
            errors.append(row)
    figure_2b = _read(root, "reports/hopID/ticket-161/figure-2b-data.csv")
    if figure_2b != sensitivity:
        errors.append("Figure 2B rows differ from the recomputed sensitivity table")
    figure_check = _check("T160/T161 plotted summary tables reconstructed from source rows", errors, {"figure2a_errors": len(errors), "figure2b_equal": figure_2b == sensitivity}, {"figure2a_errors": 0, "figure2b_equal": True})

    # Recompute aggregate timing and each T162 clock-reader summary, including Wilson limits and array sizes.
    timings = _read(root, "reports/hopID/ticket-160/reader-timing.csv")
    costs = _read(root, "reports/hopID/ticket-160/costs.csv")
    timing_fields = {"scalar": "scalar_wall_seconds", "full threshold": "full_threshold_wall_seconds", "fixed 5A template": "fixed_template_wall_seconds", "rate-aware 5-distance grid": "rate_aware_template_wall_seconds"}
    errors = []
    for cost in costs:
        total = sum(float(row[timing_fields[cost["reader"]]]) for row in timings)
        if not math.isclose(total, float(cost["measured_aggregate_reader_seconds"]), rel_tol=0.0, abs_tol=5.1e-10):
            errors.append({"reader": cost["reader"], "expected_seconds": total, "observed_seconds": cost["measured_aggregate_reader_seconds"]})
    cost_check = _check("T160 aggregate timing costs reconstructed from per-cell timings", errors, {"reader_costs": len(costs), "errors": len(errors)}, {"reader_costs": 4, "errors": 0})

    summary_rows = _read(root, "reports/hopID/ticket-162/response-reader-summary.csv")
    rows_for_reader = {
        "scalar": (paired, "scalar_read", "scalar_rate_tie_count", "scalar_wall_seconds", 1, 0),
        "full threshold": (paired, "full_read", "full_rate_tie_count", "full_threshold_wall_seconds", 64, 0),
        "fixed 5A template": (templates, "fixed_template_read", "fixed_template_tie_count", "fixed_template_wall_seconds", 64, 2),
        "rate-aware 5-distance template": (templates, "rate_aware_read", "rate_aware_distance_tie_count", "rate_aware_template_wall_seconds", 64, 10),
    }
    errors = []
    for summary in summary_rows:
        data, prediction, ties_field, timing_field, observations, candidates = rows_for_reader[summary["reader"]]
        group = [row for row in data if row["clock"] == summary["clock"]]
        count = len(group)
        correct = sum(row[prediction] == row["true_label"] for row in group)
        low, high = _wilson(correct, count)
        scalar_by_key = {(row["draw_id"], row["distance_A"], row["precision"], row["noise_sd"], row["true_label"]): row["scalar_read"] for row in paired if row["clock"] == summary["clock"]}
        disagreement = "NA" if summary["reader"] == "scalar" else sum(row[prediction] != scalar_by_key[(row["draw_id"], row["distance_A"], row["precision"], row["noise_sd"], row["true_label"])] for row in group)
        time_rows = [row for row in timings if row["clock"] == summary["clock"]]
        total_seconds = sum(float(row[timing_field]) for row in time_rows)
        input_bytes = observations * 8
        batch_bytes = 500 * input_bytes
        template_bytes = candidates * 64 * 8
        expected = {
            "draws": count,
            "correct": correct,
            "conditional_accuracy": correct / count,
            "conditional_wilson95_low": low,
            "conditional_wilson95_high": high,
            "label_abstentions": sum(row[prediction] == "" for row in group),
            "rate_or_template_tied_draws": sum(int(row[ties_field]) > 1 for row in group),
            "disagreement_with_scalar": disagreement,
            "observations_per_symbol": observations,
            "float64_observation_bytes_per_symbol": input_bytes,
            "observation_batch_array_bytes_500_draws": batch_bytes,
            "template_candidates": candidates,
            "template_array_bytes": template_bytes,
            "visible_numpy_array_bytes": batch_bytes + template_bytes,
            "mean_wall_seconds_per_500_draw_cell": total_seconds / len(time_rows),
            "sum_wall_seconds_across_160_cells": total_seconds,
        }
        for field, value in expected.items():
            if isinstance(value, str):
                agrees = summary[field] == value
            else:
                agrees = _same(summary[field], value)
            if not agrees:
                errors.append({"clock": summary["clock"], "reader": summary["reader"], "field": field, "expected": value, "observed": summary[field]})
    summary_check = _check("T162 reader uncertainty, disagreement, timing and array sizes reconstructed", errors, {"rows": len(summary_rows), "errors": len(errors)}, {"rows": 8, "errors": 0})

    return [paired_check, sensitivity_check, template_check, factor_check, figure_check, cost_check, summary_check]
