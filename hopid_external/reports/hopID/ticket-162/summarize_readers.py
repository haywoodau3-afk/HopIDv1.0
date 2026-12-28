"""Summarize the frozen synthetic reader ledgers without rerunning outcomes."""

from __future__ import annotations

import csv
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "reports/hopID/ticket-162/response-reader-summary.csv"


def read_csv(relative: str) -> list[dict[str, str]]:
    with (ROOT / relative).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def wilson(successes: int, total: int) -> tuple[float, float]:
    if total == 0:
        return math.nan, math.nan
    z = 1.959963984540054
    p = successes / total
    denominator = 1 + z * z / total
    centre = (p + z * z / (2 * total)) / denominator
    half = z * math.sqrt((p * (1 - p) + z * z / (4 * total)) / total) / denominator
    return centre - half, centre + half


def run() -> None:
    pairs = read_csv("reports/hopID/ticket-160/reader-pairs.csv")
    templates = read_csv("reports/hopID/ticket-160/template-pairs.csv")
    timing = read_csv("reports/hopID/ticket-160/reader-timing.csv")
    readers = {
        "scalar": {
            "rows": pairs,
            "prediction": "scalar_read",
            "correct": "scalar_correct",
            "observations": 1,
            "template_count": 0,
            "rate_tie": "scalar_rate_tie_count",
            "timing": "scalar_wall_seconds",
        },
        "full threshold": {
            "rows": pairs,
            "prediction": "full_read",
            "correct": "full_correct",
            "observations": 64,
            "template_count": 0,
            "rate_tie": "full_rate_tie_count",
            "timing": "full_threshold_wall_seconds",
        },
        "fixed 5A template": {
            "rows": templates,
            "prediction": "fixed_template_read",
            "correct": "fixed_template_correct",
            "observations": 64,
            "template_count": 2,
            "rate_tie": "fixed_template_tie_count",
            "timing": "fixed_template_wall_seconds",
        },
        "rate-aware 5-distance template": {
            "rows": templates,
            "prediction": "rate_aware_read",
            "correct": "rate_aware_correct",
            "observations": 64,
            "template_count": 10,
            "rate_tie": "rate_aware_distance_tie_count",
            "timing": "rate_aware_template_wall_seconds",
        },
    }

    out: list[dict[str, object]] = []
    for clock in ("absolute", "scaled"):
        clock_rows = {name: [row for row in config["rows"] if row["clock"] == clock]
                      for name, config in readers.items()}
        scalar_predictions = {
            (row["draw_id"], row["distance_A"], row["precision"], row["noise_sd"], row["true_label"]): row["scalar_read"]
            for row in clock_rows["scalar"]
        }
        for name, config in readers.items():
            rows = clock_rows[name]
            correct = sum(int(row[config["correct"]]) for row in rows)
            count = len(rows)
            abstentions = sum(row[config["prediction"]] == "" for row in rows)
            tied = sum(int(row[config["rate_tie"]]) > 1 for row in rows)
            discordant = 0
            if name != "scalar":
                for row in rows:
                    key = (row["draw_id"], row["distance_A"], row["precision"], row["noise_sd"], row["true_label"])
                    if row[config["prediction"]] != scalar_predictions[key]:
                        discordant += 1

            timing_field = str(config["timing"])
            timing_rows = [row for row in timing if row["clock"] == clock]
            time_sum = sum(float(row[timing_field]) for row in timing_rows)
            mean_batch_time = time_sum / len(timing_rows)
            observations = int(config["observations"])
            template_count = int(config["template_count"])
            input_bytes = observations * 8
            # Exact NumPy array sizes implied by the saved design (500 draws/cell).
            batch_observation_bytes = 500 * input_bytes
            template_bytes = template_count * 64 * 8
            low, high = wilson(correct, count)
            out.append({
                "clock": clock,
                "reader": name,
                "draws": count,
                "correct": correct,
                "conditional_accuracy": f"{correct / count:.8f}",
                "conditional_wilson95_low": f"{low:.8f}",
                "conditional_wilson95_high": f"{high:.8f}",
                "label_abstentions": abstentions,
                "rate_or_template_tied_draws": tied,
                "disagreement_with_scalar": "NA" if name == "scalar" else discordant,
                "observations_per_symbol": observations,
                "float64_observation_bytes_per_symbol": input_bytes,
                "observation_batch_array_bytes_500_draws": batch_observation_bytes,
                "template_candidates": template_count,
                "template_array_bytes": template_bytes,
                "visible_numpy_array_bytes": batch_observation_bytes + template_bytes,
                "mean_wall_seconds_per_500_draw_cell": f"{mean_batch_time:.9f}",
                "sum_wall_seconds_across_160_cells": f"{time_sum:.9f}",
                "memory_scope": "exact visible array sizes; process peak RSS not measured",
                "uncertainty_scope": "conditional synthetic draws pooled over frozen settings; not a protein population interval",
            })

    fields = list(out[0])
    with OUT.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(out)


if __name__ == "__main__":
    run()
