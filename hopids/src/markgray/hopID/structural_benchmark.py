"""Bounded, paired benchmark for virtual HopID-S descriptors.

Candidate safety is checked once and combined edits are checked for each write.
All comparisons share the same input, key, target, candidate set and noise.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, replace
import math
import time
from typing import Any

from .structural_evaluation import (
    displacement, gaussian_challenge, matched_contrast, steric_repack,
)
from .structural_protocol import ProtocolConfig, channel_value, channels, quantize, read_payload
from .structural_watermark import validate_variant


@dataclass(frozen=True)
class BenchmarkSettings:
    betas: tuple[float, ...] = (0.8, 1.1, 1.4)
    steps: tuple[float, ...] = (0.08, 0.12)
    rmsd_budgets: tuple[float, ...] = (0.05, 0.15)
    sigmas: tuple[float, ...] = (0., 0.03, 0.10)
    seeds: tuple[int, ...] = (0, 1)
    rmsd_tolerance: float = 0.01
    maximum_tolerance: float = 0.10
    minimum_margin: float = 0.05
    repack: bool = True
    site_policy: str = "keyed-v1"

    def __post_init__(self):
        for values in (self.betas, self.steps, self.rmsd_budgets):
            if not values or any(not math.isfinite(v) or v <= 0 for v in values):
                raise ValueError("positive finite sweep values required")
        if not self.sigmas or any(not math.isfinite(v) or v < 0 for v in self.sigmas):
            raise ValueError("nonnegative finite noise levels required")
        if not self.seeds or len(set(self.seeds)) != len(self.seeds):
            raise ValueError("distinct seeds required")
        if self.rmsd_tolerance < 0 or self.maximum_tolerance < 0:
            raise ValueError("nonnegative matching tolerances required")
        if not 0 <= self.minimum_margin < .5:
            raise ValueError("invalid minimum margin")
        if self.site_policy not in ("keyed-v1", "backbone-clearance-v2"):
            raise ValueError("unknown site policy")


def prepare_candidates(original, candidates, protected):
    """Keep validated single-residue candidates and their squared displacement."""
    reference = {a.key: a for a in original.atoms}
    if len(reference) != len(original.atoms):
        raise ValueError("duplicate original atom")
    options = {}
    rejected = 0
    for candidate in candidates:
        if len(candidate.atoms) != len(reference) or {a.key for a in candidate.atoms} != reference.keys():
            rejected += 1
            continue
        changed = [a for a in candidate.atoms if a.xyz != reference[a.key].xyz]
        if not changed:
            continue
        residues = {a.key.residue_key for a in changed}
        if len(residues) != 1 or not validate_variant(original, candidate, protected)["accepted"]:
            rejected += 1
            continue
        cost = sum(math.dist(a.xyz, reference[a.key].xyz)**2 for a in changed)
        options.setdefault(next(iter(residues)), []).append((cost, candidate))
    for values in options.values():
        values.sort(key=lambda item: item[0])
    return options, rejected


def benchmark_write(original, key, method, target, options, protected, config):
    """Minimum-displacement write from prepared options, with per-slot feasibility."""
    if not target or any(type(b) is not int or b not in (0, 1) for b in target):
        raise ValueError("nonempty binary target required")
    selected = channels(original, key, config.site_policy)[:len(target)]
    if len(selected) != len(target):
        return None, {"status": "insufficient_channels", "slots": []}
    step = config.path_step if method in ("multihop", "edge-summary") else config.distance_step
    chosen = {a.key: a for a in original.atoms}
    slots = []
    for channel, bit in zip(selected, target):
        residue = channel.mobile.residue_key
        available = {0: [], 1: []}
        for cost, candidate in [(0., original)] + options.get(residue, []):
            try:
                value = channel_value(candidate, channel, method, config)
            except KeyError:
                continue
            q = quantize(value, step, config.minimum_margin)
            if q.bit is not None:
                available[q.bit].append((cost, -q.margin, candidate))
        slots.append({"residue": residue, "target": bit,
                      "writable": [bool(available[b]) for b in (0, 1)]})
        if available[bit]:
            _, _, candidate = min(available[bit], key=lambda v: (v[0], v[1]))
            for atom in candidate.atoms:
                if atom.key.residue_key == residue:
                    chosen[atom.key] = atom
    if any(not slot["writable"][slot["target"]] for slot in slots):
        return None, {"status": "unreachable", "slots": slots}
    marked = replace(original, atoms=tuple(chosen[a.key] for a in original.atoms))
    geometry = validate_variant(original, marked, protected)
    if not geometry["accepted"]:
        return None, {"status": "joint_geometry_rejected", "slots": slots,
                      "reasons": geometry.get("reasons", [])}
    if read_payload(marked, key, method, len(target), config) != tuple(target):
        return None, {"status": "joint_read_mismatch", "slots": slots}
    return marked, {"status": "written", "slots": slots, **displacement(original, marked)}


def run_benchmark(original, key: bytes, candidates, protected, target: tuple[int, ...],
                  settings: BenchmarkSettings = BenchmarkSettings()) -> dict:
    """Evaluate matched distance, edge-summary and multihop methods on one structure.

    Repacking uses the limited greedy chi1 clash-only proxy on the first
    beta/step setting only. Budget filtering uses the least-displacement write
    and does not rerun search per budget. Pair differences are conditional on
    common realized distortion support. Failed attempts remain in the ledger.
    """
    start = time.monotonic()
    options, rejected = prepare_candidates(original, candidates, protected)
    writes, rows, contrasts = [], [], []
    repacks: list[dict[str, Any]] = []
    methods = ("distance", "edge-summary", "multihop")
    for beta in settings.betas:
        for step in settings.steps:
            config = ProtocolConfig(beta=beta, distance_step=step, path_step=step,
                                    minimum_margin=settings.minimum_margin,
                                    site_policy=settings.site_policy)
            for method in methods:
                clock = time.monotonic()
                marked, info = benchmark_write(original, key, method, target, options, protected, config)
                writes.append({"beta": beta, "step": step, "method": method, **info,
                               "seconds": time.monotonic()-clock})
                for budget in settings.rmsd_budgets:
                    valid = marked is not None and info["rmsd"] <= budget
                    for sigma in settings.sigmas:
                        for seed in ((settings.seeds[0],) if sigma == 0 else settings.seeds):
                            observed = None
                            if valid:
                                challenged = gaussian_challenge(marked, sigma, seed)
                                observed = read_payload(challenged, key, method, len(target), config)
                                if method == "distance":
                                    equivalent = read_payload(challenged, key, "single-hop", len(target), config)
                                    if observed != equivalent:
                                        raise AssertionError("distance and single-hop disagree")
                            rows.append({"beta": beta, "step": step, "method": method,
                                "budget": budget, "sigma": sigma, "seed": seed, "written": valid,
                                "status": info["status"] if marked is None else
                                          ("written" if valid else "distortion_budget"),
                                "rmsd": info.get("rmsd"), "max_displacement": info.get("max_displacement"),
                                "observed": observed, "exact": observed == tuple(target)})
                if settings.repack and beta == settings.betas[0] and step == settings.steps[0]:
                    if marked is None:
                        repacks.append({"method": method, "status": "no_write"})
                    else:
                        challenged, diagnostics = steric_repack(marked, protected, settings.seeds[0])
                        observed = read_payload(challenged, key, method, len(target), config)
                        repacks.append({"method": method, "status": "evaluated",
                            "observed": observed, "exact": observed == tuple(target),
                            "challenge_displacement": displacement(marked, challenged),
                            "diagnostics": diagnostics})
    for beta in settings.betas:
        for step in settings.steps:
            for budget in settings.rmsd_budgets:
                for sigma in settings.sigmas:
                    group = [r for r in rows if (r["beta"], r["step"], r["budget"], r["sigma"]) ==
                             (beta, step, budget, sigma)]
                    def select(method):
                        return [{"pair": r["seed"], "rmsd": r["rmsd"] if r["written"] else None,
                                 "max_displacement": r["max_displacement"], "exact": r["exact"]}
                                for r in group if r["method"] == method]
                    for baseline in ("distance", "edge-summary"):
                        contrasts.append({"beta": beta, "step": step, "budget": budget, "sigma": sigma,
                            "contrast": "multihop-minus-" + baseline,
                            **matched_contrast(select("multihop"), select(baseline),
                                settings.rmsd_tolerance, settings.maximum_tolerance)})
    return {"settings": asdict(settings), "target": target, "candidate_rejections": rejected,
            "writes": writes, "trials": rows, "contrasts": contrasts, "repacking": repacks,
            "seconds": time.monotonic()-start,
            "limitations": ["Virtual geometric descriptors with assumed beta",
                "Single-residue candidate search and minimum-displacement joint assembly",
                "Repacking is a greedy chi1 clash-only proxy, not force-field optimization",
                "Noise repetitions are conditional on one structure",
                "Matched differences exclude unmatched writes; all attempts remain in trials"]}


def select_primary(reports: dict[str, dict], *, sigma: float, budget: float,
                   method: str = "multihop") -> dict:
    """Choose a shared setting on development data only.

    Rank by mean per-protein exact recovery over all scheduled trials, then
    lowest mean realized RMSD among written copies, then proximity to the
    reference beta and step. Record every candidate score for audit.
    """
    if not reports or method not in ("distance", "edge-summary", "multihop"):
        raise ValueError("development reports and valid method required")
    grouped: dict[tuple[float, float], dict[str, list[dict[str, Any]]]] = {}
    for protein, report in sorted(reports.items()):
        rows = [r for r in report["trials"] if r["method"] == method
                and r["sigma"] == sigma and r["budget"] == budget]
        if not rows:
            raise ValueError(f"no matching trials for {protein}")
        by_setting: dict[tuple[float, float], list[dict[str, Any]]] = {}
        for r in rows:
            by_setting.setdefault((r["beta"], r["step"]), []).append(r)
        for setting, trials in by_setting.items():
            grouped.setdefault(setting, {})[protein] = trials
    scores: list[dict[str, Any]] = []
    for (beta, step), by_protein in sorted(grouped.items()):
        if len(by_protein) != len(reports):
            raise ValueError("all proteins must use the same settings")
        rates = [sum(bool(r["exact"]) for r in rows)/len(rows)
                 for rows in by_protein.values()]
        distortions = [r["rmsd"] for rows in by_protein.values() for r in rows if r["written"]]
        scores.append(dict(beta=beta, step=step, mean_exact=sum(rates)/len(rates),
                           mean_rmsd=sum(distortions)/len(distortions) if distortions else None))
    chosen = min(scores, key=lambda s: (-s["mean_exact"],
        s["mean_rmsd"] if s["mean_rmsd"] is not None else float("inf"),
        abs(s["beta"]-1.1), abs(s["step"]-.12), s["beta"], s["step"]))
    return dict(selected=chosen, scores=scores, sigma=sigma, budget=budget, method=method,
                scope="development only", informative=any(s["mean_exact"] > 0 for s in scores))
