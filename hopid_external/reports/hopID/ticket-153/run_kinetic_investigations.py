"""Run frozen T159–161 synthetic two-state clock and reader investigations."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import platform
import sys
import time
from pathlib import Path

import numpy as np

from markgray.hopID.hopping import MarcusParameters, marcus_hopping_rate
from two_state import classify_scalar, occupancy_state1


ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "reports/hopID"
T61 = ROOT / "reports/hopID/ticket-61/replay"
T157 = OUT / "ticket-157"


def _write_csv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _wilson(successes: int, count: int, z: float = 1.959963984540054) -> tuple[float, float]:
    if not count:
        return math.nan, math.nan
    p = successes / count
    denom = 1 + z * z / count
    center = (p + z * z / (2 * count)) / denom
    half = z * math.sqrt((p * (1 - p) + z * z / (4 * count)) / count) / denom
    return center - half, center + half


def _nearest_templates(values: np.ndarray, templates: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    errors = np.mean((values[:, None, :] - templates[None, :, :]) ** 2, axis=2)
    best = np.min(errors, axis=1)
    ties = np.sum(np.isclose(errors, best[:, None], rtol=0.0, atol=1e-13), axis=1)
    choice = np.argmin(errors, axis=1)
    return choice, ties


def _nearest_template_labels(
    values: np.ndarray, templates: np.ndarray, candidate_labels: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    errors = np.mean((values[:, None, :] - templates[None, :, :]) ** 2, axis=2)
    best = np.min(errors, axis=1)
    tied = np.isclose(errors, best[:, None], rtol=0.0, atol=1e-13)
    ties = np.sum(tied, axis=1)
    choices = np.argmin(errors, axis=1)
    has_zero = np.any(tied & (candidate_labels[None, :] == 0), axis=1)
    has_one = np.any(tied & (candidate_labels[None, :] == 1), axis=1)
    predictions = candidate_labels[choices].astype(int)
    predictions[has_zero & has_one] = -1
    return predictions, ties, choices


def _make_parameters() -> MarcusParameters:
    config = json.loads((T61 / "experiments/hopID/ticket-36/short-id-config.json").read_text())
    return MarcusParameters(**config["marcus_parameters"])


def run() -> dict[str, object]:
    started = time.perf_counter()
    params = _make_parameters()
    design = json.loads((T157 / "analysis-plan.json").read_text())
    freeze = json.loads((T157 / "freeze.json").read_text())
    if not freeze["frozen_before_outcome_generation"]:
        raise RuntimeError("T157 design was not frozen before outcome generation")

    distances = np.asarray(design["distance_angstrom"], dtype=float)
    rate = np.asarray([marcus_hopping_rate(float(d), 0.0, params) for d in distances])
    tau = 1.0 / (2.0 * rate)
    d_index = {float(d): index for index, d in enumerate(distances)}
    u = np.linspace(design["relative_grid"]["start"], design["relative_grid"]["stop"], design["sample_count"])
    reference_tau = tau[d_index[float(design["reference_distance_angstrom"])]]
    t_abs = u * reference_tau
    labels = design["labels"]
    clocks = ("absolute", "scaled")
    precision = design["precision"]
    noise_levels = design["noise_sd_occupancy_units"]
    draws = int(design["draws_per_setting_label"])
    rng = np.random.default_rng(int(design["master_seed"]))
    noise_bank = rng.standard_normal((draws, len(u)))

    # T159 deterministic response rows and both plotted axes.
    clock_attempts = []
    figure_1 = []
    clock_summary = []
    for d, d_tau, k in zip(distances, tau, rate, strict=True):
        for label in labels:
            for clock in clocks:
                times = t_abs if clock == "absolute" else u * d_tau
                values = np.asarray([occupancy_state1(label, float(t), float(d_tau)) for t in times])
                reference_tau_for_clock = tau[d_index[float(design["reference_distance_angstrom"])]]
                reference_times = t_abs if clock == "absolute" else u * reference_tau_for_clock
                reference_values = np.asarray([
                    occupancy_state1(label, float(t), float(reference_tau_for_clock))
                    for t in reference_times
                ])
                scaled_values = np.asarray([
                    occupancy_state1(label, float(u_value * d_tau), float(d_tau))
                    for u_value in u
                ])
                reference_scaled_values = np.asarray([
                    occupancy_state1(label, float(u_value * reference_tau_for_clock), float(reference_tau_for_clock))
                    for u_value in u
                ])
                clock_attempts.append({
                    "setting_id": f"d{d:g}-{clock}-b{label}", "distance_A": f"{d:g}",
                    "rate_k_s-1": f"{k:.12g}", "tau_s": f"{d_tau:.12g}",
                    "clock": clock, "label": label, "samples": len(values),
                    "first_occupancy": f"{values[0]:.12g}", "scalar_index_32": f"{values[32]:.12g}",
                    "last_occupancy": f"{values[-1]:.12g}",
                    "template_gap_at_index_32": f"{abs(2*values[32]-1):.12g}",
                    "max_abs_trace_difference_vs_5A_same_clock": f"{np.max(np.abs(values-reference_values)):.12g}",
                    "max_scaled_trace_error_vs_5A": f"{np.max(np.abs(scaled_values-reference_scaled_values)):.12g}",
                    "source": "analytic expected occupancy; no stochastic trajectory",
                })
                for index, (scaled_time, physical_time, value) in enumerate(zip(u, times, values, strict=True)):
                    figure_1.append({
                        "distance_A": f"{d:g}", "label": label, "clock": clock,
                        "sample_index": index, "dimensionless_u": f"{scaled_time:.12g}",
                        "physical_time_s": f"{physical_time:.12g}", "occupancy_state1": f"{value:.12g}",
                    })
                clock_summary.append({
                    "distance_A": f"{d:g}", "label": label, "clock": clock,
                    "rate_k_s-1": f"{k:.12g}", "tau_s": f"{d_tau:.12g}",
                    "max_trace_difference_vs_5A_same_clock": f"{np.max(np.abs(values-reference_values)):.12g}",
                    "max_scaled_trace_error_vs_5A": f"{np.max(np.abs(scaled_values-reference_scaled_values)):.12g}",
                    "gap_between_labels_at_index32": f"{math.exp(-float(u[32])):.12g}",
                    "interpretation": "scaled traces collapse; fixed-time traces vary with assumed rate",
                })

    # T160–161 matched observations. One row is one synthetic noise draw nested
    # in a fixed model setting; it is not an independent protein.
    draw_rows = []
    sensitivity = []
    discordance = []
    figure_2a = []
    template_pairs = []
    template_summaries = []
    timing_rows = []
    timing_totals = {"scalar": 0.0, "full": 0.0, "fixed_template": 0.0, "rate_aware_template": 0.0}
    rate_templates: dict[str, np.ndarray] = {}
    for clock in clocks:
        for candidate_label in labels:
            template_rows = []
            for candidate_d, candidate_tau in zip(distances, tau, strict=True):
                candidate_times = t_abs if clock == "absolute" else u * candidate_tau
                template_rows.append([occupancy_state1(candidate_label, float(t), float(candidate_tau)) for t in candidate_times])
            rate_templates[f"{clock}-{candidate_label}"] = np.asarray(template_rows)

    for d, d_tau, k in zip(distances, tau, rate, strict=True):
        for clock in clocks:
            times = t_abs if clock == "absolute" else u * d_tau
            for label in labels:
                expected = np.asarray([occupancy_state1(label, float(t), float(d_tau)) for t in times])
                for noise_sd in noise_levels:
                    noisy = np.clip(expected[None, :] + float(noise_sd) * noise_bank, 0.0, 1.0)
                    for decimals in precision:
                        observed = noisy.copy() if decimals == "float64" else np.round(noisy, int(decimals))
                        scalar_start = time.perf_counter()
                        scalar_values = observed[:, int(design["scalar_index_zero_based"])]
                        scalar_pred = np.asarray([classify_scalar(float(x)) for x in scalar_values], dtype=object)
                        scalar_elapsed = time.perf_counter() - scalar_start
                        full_start = time.perf_counter()
                        full_margin = np.mean(observed - 0.5, axis=1)
                        full_pred = np.where(full_margin == 0.0, -1, (full_margin > 0.0).astype(int))
                        full_elapsed = time.perf_counter() - full_start
                        templates = rate_templates[f"{clock}-0"]
                        templates = np.concatenate([templates, rate_templates[f"{clock}-1"]], axis=0)
                        scalar_choice, scalar_ties = _nearest_templates(observed[:, int(design["scalar_index_zero_based"]):int(design["scalar_index_zero_based"])+1], templates[:, int(design["scalar_index_zero_based"]):int(design["scalar_index_zero_based"])+1])
                        template_start = time.perf_counter()
                        reference_index = d_index[float(design["reference_distance_angstrom"])]
                        fixed_templates = np.vstack([
                            rate_templates[f"{clock}-0"][reference_index],
                            rate_templates[f"{clock}-1"][reference_index],
                        ])
                        fixed_choice, fixed_ties = _nearest_templates(observed, fixed_templates)
                        fixed_elapsed = time.perf_counter() - template_start
                        aware_start = time.perf_counter()
                        full_choice, full_ties = _nearest_templates(observed, templates)
                        template_labels = np.asarray([0] * len(distances) + [1] * len(distances))
                        aware_label_pred, aware_ties, aware_choice = _nearest_template_labels(
                            observed, templates, template_labels,
                        )
                        aware_elapsed = time.perf_counter() - aware_start
                        timing_totals["scalar"] += scalar_elapsed
                        timing_totals["full"] += full_elapsed
                        timing_totals["fixed_template"] += fixed_elapsed
                        timing_totals["rate_aware_template"] += aware_elapsed
                        timing_rows.append({
                            "distance_A": f"{d:g}", "clock": clock, "precision": decimals,
                            "noise_sd": noise_sd, "label": label, "draws": draws,
                            "scalar_wall_seconds": f"{scalar_elapsed:.9f}",
                            "full_threshold_wall_seconds": f"{full_elapsed:.9f}",
                            "fixed_template_wall_seconds": f"{fixed_elapsed:.9f}",
                            "rate_aware_template_wall_seconds": f"{aware_elapsed:.9f}",
                            "observed_array_bytes": int(observed.nbytes),
                        })
                        scalar_rate_unique = scalar_ties == 1
                        full_rate_unique = full_ties == 1
                        true_joint = d_index[float(d)] + (len(distances) if label else 0)
                        scalar_rate_correct = int(np.sum((scalar_choice == true_joint) & scalar_rate_unique))
                        full_rate_correct = int(np.sum((full_choice == true_joint) & full_rate_unique))
                        scalar_correct = np.asarray([value == label for value in scalar_pred])
                        full_correct = full_pred == label
                        fixed_pred = np.where(fixed_ties == 1, fixed_choice, -1)
                        fixed_correct = fixed_pred == label
                        aware_correct = aware_label_pred == label
                        scalar_covered = np.asarray([value is not None for value in scalar_pred])
                        full_covered = full_pred >= 0
                        scalar_n = int(np.sum(scalar_covered))
                        full_n = int(np.sum(full_covered))
                        scalar_ok = int(np.sum(scalar_correct & scalar_covered))
                        full_ok = int(np.sum(full_correct & full_covered))
                        scalar_only = int(np.sum(scalar_correct & scalar_covered & ~(full_correct & full_covered)))
                        full_only = int(np.sum(full_correct & full_covered & ~(scalar_correct & scalar_covered)))
                        scalar_ci = _wilson(scalar_ok, scalar_n) if scalar_n and noise_sd else (math.nan, math.nan)
                        full_ci = _wilson(full_ok, full_n) if full_n and noise_sd else (math.nan, math.nan)
                        cell = {
                            "distance_A": f"{d:g}", "rate_k_s-1": f"{k:.12g}", "tau_s": f"{d_tau:.12g}",
                            "clock": clock, "precision": decimals, "noise_sd": noise_sd, "label": label,
                            "draws": draws, "scalar_correct": scalar_ok, "scalar_abstentions": draws-scalar_n,
                            "full_correct": full_ok, "full_abstentions": draws-full_n,
                            "scalar_accuracy_all_draws": f"{scalar_ok/draws:.8f}",
                            "full_accuracy_all_draws": f"{full_ok/draws:.8f}",
                            "scalar_coverage": f"{scalar_n/draws:.8f}", "full_coverage": f"{full_n/draws:.8f}",
                            "scalar_conditional_wilson95_low": f"{scalar_ci[0]:.8f}" if math.isfinite(scalar_ci[0]) else "",
                            "scalar_conditional_wilson95_high": f"{scalar_ci[1]:.8f}" if math.isfinite(scalar_ci[1]) else "",
                            "full_conditional_wilson95_low": f"{full_ci[0]:.8f}" if math.isfinite(full_ci[0]) else "",
                            "full_conditional_wilson95_high": f"{full_ci[1]:.8f}" if math.isfinite(full_ci[1]) else "",
                            "scalar_rate_correct_unique": scalar_rate_correct,
                            "full_rate_correct_unique": full_rate_correct,
                            "scalar_rate_ties": int(np.sum(~scalar_rate_unique)),
                            "full_rate_ties": int(np.sum(~full_rate_unique)),
                            "paired_scalar_only_correct": scalar_only, "paired_full_only_correct": full_only,
                            "conditional_unit": "synthetic Gaussian draw; not protein",
                        }
                        sensitivity.append(cell)
                        discordance.append({
                            "distance_A": f"{d:g}", "clock": clock, "precision": decimals,
                            "noise_sd": noise_sd, "label": label, "draws": draws,
                            "scalar_only_correct": scalar_only, "full_only_correct": full_only,
                            "both_correct": int(np.sum(scalar_correct & full_correct & scalar_covered & full_covered)),
                            "both_incorrect_or_abstain": draws - scalar_only - full_only - int(np.sum(scalar_correct & full_correct & scalar_covered & full_covered)),
                        })
                        figure_2a.append({
                            "distance_A": f"{d:g}", "clock": clock, "precision": decimals,
                            "noise_sd": noise_sd, "label": label,
                            "scalar_accuracy": f"{scalar_ok/draws:.8f}", "full_accuracy": f"{full_ok/draws:.8f}",
                            "scalar_coverage": f"{scalar_n/draws:.8f}", "full_coverage": f"{full_n/draws:.8f}",
                        })
                        template_summaries.append({
                            "distance_A": f"{d:g}", "clock": clock, "precision": decimals,
                            "noise_sd": noise_sd, "label": label, "draws": draws,
                            "fixed_template_correct": int(np.sum(fixed_correct)),
                            "fixed_template_ties": int(np.sum(fixed_ties > 1)),
                            "rate_aware_correct": int(np.sum(aware_correct)),
                            "rate_aware_label_ties": int(np.sum(aware_label_pred < 0)),
                            "rate_aware_distance_ties": int(np.sum(aware_ties > 1)),
                            "fixed_template_accuracy": f"{np.mean(fixed_correct):.8f}",
                            "rate_aware_accuracy": f"{np.mean(aware_correct):.8f}",
                        })
                        for draw_index in range(draws):
                            scalar_read = scalar_pred[draw_index]
                            full_read = int(full_pred[draw_index]) if full_pred[draw_index] >= 0 else None
                            draw_rows.append({
                                "draw_id": draw_index, "distance_A": f"{d:g}", "clock": clock,
                                "precision": decimals, "noise_sd": noise_sd, "true_label": label,
                                "scalar_read": scalar_read, "full_read": full_read,
                                "scalar_correct": int(scalar_read == label), "full_correct": int(full_read == label),
                                "scalar_rate_tie_count": int(scalar_ties[draw_index]),
                                "full_rate_tie_count": int(full_ties[draw_index]),
                                "scalar_joint_rate_prediction": int(scalar_choice[draw_index]) if scalar_rate_unique[draw_index] else "",
                                "full_joint_rate_prediction": int(full_choice[draw_index]) if full_rate_unique[draw_index] else "",
                                "rate_scale_source": "trace only; timestamp-only view is separate in T159",
                            })
                            template_pairs.append({
                                "draw_id": draw_index, "distance_A": f"{d:g}", "clock": clock,
                                "precision": decimals, "noise_sd": noise_sd, "true_label": label,
                                "fixed_template_read": int(fixed_pred[draw_index]) if fixed_pred[draw_index] >= 0 else "",
                                "fixed_template_correct": int(fixed_correct[draw_index]),
                                "fixed_template_tie_count": int(fixed_ties[draw_index]),
                                "rate_aware_read": int(aware_label_pred[draw_index]) if aware_label_pred[draw_index] >= 0 else "",
                                "rate_aware_correct": int(aware_correct[draw_index]),
                                "rate_aware_distance_tie_count": int(aware_ties[draw_index]),
                                "rate_aware_candidate_index": int(aware_choice[draw_index]),
                            })

    # T159 views separate occupancy information from schedule metadata.
    timestamp_rows = []
    for true_d, true_tau in zip(distances, tau, strict=True):
        for clock in clocks:
            true_times = t_abs if clock == "absolute" else u * true_tau
            candidate_time_vectors = [t_abs if clock == "absolute" else u * candidate_tau for candidate_tau in tau]
            errors = [float(np.mean((true_times - candidate) ** 2)) for candidate in candidate_time_vectors]
            best = min(errors)
            ties = [idx for idx, error in enumerate(errors) if math.isclose(error, best, rel_tol=0.0, abs_tol=1e-30)]
            for view in ("occupancy_only", "occupancy_plus_physical_timestamps", "physical_timestamps_only"):
                timestamp_rows.append({
                    "true_distance_A": f"{true_d:g}", "clock": clock, "view": view,
                    "occupancy_rate_scale_identifiable": str(clock == "absolute" and view != "physical_timestamps_only").lower(),
                    "timestamp_rate_scale_identifiable": str(view != "occupancy_only" and len(ties) == 1).lower(),
                    "timestamp_candidate_count": len(ties) if view != "occupancy_only" else "",
                    "timestamp_decoded_distance_A": f"{distances[ties[0]]:g}" if len(ties) == 1 and view != "occupancy_only" else "",
                    "note": "relative schedule timestamps carry the assumed tau by construction" if clock == "scaled" else "absolute schedule timestamps are shared across rates",
                })

    _write_csv(OUT / "ticket-159/clock-attempts.csv", clock_attempts, list(clock_attempts[0]))
    _write_csv(OUT / "ticket-159/clock-summary.csv", clock_summary, list(clock_summary[0]))
    _write_csv(OUT / "ticket-159/clock-views.csv", timestamp_rows, list(timestamp_rows[0]))
    _write_csv(OUT / "ticket-159/figure-1-data.csv", figure_1, list(figure_1[0]))
    (OUT / "ticket-159/interpretation.md").write_text(
        "# T159 · Clock comparison\n\n"
        f"The frozen grid has {len(distances)} assumed distances, two initial labels, two schedules and 64 expected-occupancy samples per trace. The absolute schedule is common across rates. The scaled schedule is built from each case's true `tau`. Maximum scaled-trace deviation from the 5 Å trace is reported in `clock-attempts.csv` and is at floating-point round-off.\n\n"
        "The occupancy-only scaled view cannot identify the common rate scale. When physical timestamps are supplied for the scaled schedule, those timestamps identify the assumed `tau` because the schedule was constructed from it. The absolute schedule's timestamps are identical across rates and add no rate information. This is a schedule-information result in a hypothetical model, not a protein kinetic measurement.\n",
        encoding="utf-8")
    _write_csv(OUT / "ticket-160/reader-pairs.csv", draw_rows, list(draw_rows[0]))
    _write_csv(OUT / "ticket-160/discordance.csv", discordance, list(discordance[0]))
    _write_csv(OUT / "ticket-160/template-pairs.csv", template_pairs, list(template_pairs[0]))
    _write_csv(OUT / "ticket-160/template-summary.csv", template_summaries, list(template_summaries[0]))
    _write_csv(OUT / "ticket-160/reader-timing.csv", timing_rows, list(timing_rows[0]))
    edge_cases = []
    for label in labels:
        rounded_value = round(occupancy_state1(label, 5.0, 1.0), 2)
        late_value = occupancy_state1(label, 100.0, 1.0)
        edge_cases.extend([
            {"case": "rounded boundary", "label": label, "u": 5, "occupancy": f"{rounded_value:.12g}",
             "reader_result": "abstain" if classify_scalar(rounded_value) is None else "classified",
             "included_in_primary_grid": False, "reason": "ticket acceptance edge check outside primary grid"},
            {"case": "late saturation", "label": label, "u": 100, "occupancy": f"{late_value:.12g}",
             "reader_result": "abstain" if classify_scalar(late_value) is None else "classified",
             "included_in_primary_grid": False, "reason": "ticket acceptance edge check outside primary grid"},
            {"case": "missing observation", "label": label, "u": "unavailable", "occupancy": "",
             "reader_result": "rejected as unavailable", "included_in_primary_grid": False,
             "reason": "no imputation or replacement"},
        ])
    _write_csv(OUT / "ticket-160/edge-cases.csv", edge_cases, list(edge_cases[0]))
    costs = [
        {"reader": "scalar", "occupancy_observations_per_symbol": 1, "float64_value_bytes": 8,
         "template_candidates": 2, "measured_aggregate_reader_seconds": f"{timing_totals['scalar']:.9f}",
         "timing_field_used": "clock-dependent", "note": "synthetic classifier only"},
        {"reader": "full threshold", "occupancy_observations_per_symbol": len(u), "float64_value_bytes": len(u)*8,
         "template_candidates": 0, "measured_aggregate_reader_seconds": f"{timing_totals['full']:.9f}",
         "timing_field_used": "clock-dependent", "note": "mean signed displacement"},
        {"reader": "fixed 5A template", "occupancy_observations_per_symbol": len(u), "float64_value_bytes": len(u)*8,
         "template_candidates": 2, "measured_aggregate_reader_seconds": f"{timing_totals['fixed_template']:.9f}",
         "timing_field_used": "clock-dependent", "note": "cannot inspect the case rate or distance"},
        {"reader": "rate-aware 5-distance grid", "occupancy_observations_per_symbol": len(u), "float64_value_bytes": len(u)*8,
         "template_candidates": 2*len(distances), "measured_aggregate_reader_seconds": f"{timing_totals['rate_aware_template']:.9f}",
         "timing_field_used": "clock-dependent", "note": "joint label and distance template; synthetic runtime only"},
    ]
    _write_csv(OUT / "ticket-160/costs.csv", costs, list(costs[0]))
    _write_csv(OUT / "ticket-160/figure-2a-data.csv", figure_2a, list(figure_2a[0]))
    _write_csv(OUT / "ticket-161/sensitivity-grid.csv", sensitivity, list(sensitivity[0]))
    _write_csv(OUT / "ticket-161/draw-ledger.csv", draw_rows, list(draw_rows[0]))
    _write_csv(OUT / "ticket-161/figure-2b-data.csv", sensitivity, list(sensitivity[0]))
    (OUT / "ticket-161/limits.md").write_text(
        "# T161 · Sensitivity limits\n\n"
        "The complete frozen grid is in `sensitivity-grid.csv`; every planned draw is in `draw-ledger.csv`. Distances are model inputs converted to hypothetical Marcus rates at zero driving force. Noise SD and decimal rounding are illustrative, with no instrument calibration. Draws are nested synthetic measurement perturbations, not independent proteins or molecular trajectories.\n\n"
        "The scaled-only trace templates are rate-degenerate by construction. Any rate-grid score from physical time is conditional on admitting the timing view. Rounding can create ties and Gaussian noise can create classification errors. These results describe only the frozen grid and do not support extrapolation to proteins, real cofactor distances, or measured electron transfer.\n",
        encoding="utf-8")
    elapsed = time.perf_counter() - started
    files = sorted((OUT / "ticket-159").glob("*")) + sorted((OUT / "ticket-160").glob("*")) + sorted((OUT / "ticket-161").glob("*"))
    return {
        "protocol_version": design["protocol_version"], "freeze_sha256": freeze["manifest_sha256"],
        "distance_angstrom": distances.tolist(), "rate_s-1": rate.tolist(), "tau_s": tau.tolist(),
        "clock_traces": len(clock_attempts), "sensitivity_cells": len(sensitivity),
        "draw_rows": len(draw_rows), "paired_draws_per_cell": draws,
        "template_pair_rows": len(template_pairs),
        "measured_reader_seconds": timing_totals,
        "elapsed_seconds": elapsed, "python": sys.version, "platform": platform.platform(),
        "source_file_sha256": {str(path.relative_to(ROOT)): _sha256(path) for path in files},
        "population_inference": False,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
