"""Run development controls and challenges against saved HopID-S writes.

This runner consumes the study ledger and its marked coordinate files. It never
uses a validation roster. Wrong-key uncertainty is conditional on each protein,
and repeated noise fields are not independent protein samples.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
from typing import Any

import numpy as np

from .structural_evaluation import (
    binomial_upper, bit_dependence, displacement, environment_record, exchange,
    first_crossing, gaussian_challenge, steric_repack, Trial, undo_rigid,
    zero_match_budget,
)
from .structural_protocol import ProtocolConfig, channels
from .structural_study import blind_batch_read, blind_file_read
from .structural_watermark import load_structure, protected_residues

ROOT = Path(__file__).resolve().parents[3]
# All formats use the same metadata-free writer. Precision is in Å.
TRANSFORMS = ("pdb-3", "cif-3", "cif-2", "cif-1", "cif-6-rigid",
              "pdb-to-cif", "cif-to-pdb", "composed")
SIGMAS = (0., .01, .03, .05, .10)
NOISE_SEEDS = (0, 1, 2)


def transform(structure, name: str):
    """Return exchanged coordinates and scoring-only frame correction."""
    with tempfile.TemporaryDirectory(prefix="hopid-s-exchange-") as tmp:
        if name in ("pdb-3", "cif-3", "cif-2", "cif-1", "cif-6-rigid"):
            fmt = "pdb" if name.startswith("pdb") else "cif"
            precision = int(name.split("-")[1])
            rigid = 17 if name.endswith("rigid") else None
            return exchange(structure, tmp, fmt, precision=precision,
                            order_seed=23, rigid_seed=rigid)
        if name in ("pdb-to-cif", "cif-to-pdb"):
            first, second = ("pdb", "cif") if name == "pdb-to-cif" else ("cif", "pdb")
            intermediate, _, _ = exchange(structure, tmp, first, precision=3, order_seed=7)
            return exchange(intermediate, tmp, second, precision=3, order_seed=23)
        if name == "composed":
            intermediate, rotation, translation = exchange(
                structure, tmp, "cif", precision=6, order_seed=7, rigid_seed=17)
            final, _, _ = exchange(intermediate, tmp, "pdb", precision=3, order_seed=23)
            return final, rotation, translation
        raise ValueError("unknown transform")


def wrong_key(key: bytes, seed: int, index: int) -> bytes:
    value = hashlib.sha256(b"hopID-S/development-controls/" + key + b"/" +
                           str(seed).encode() + b"/" + str(index).encode()).digest()
    if value == key:
        raise ValueError("wrong key collision")
    return value


def inspect_read(structure, key, method, length, config):
    """Commit the reader output before accessing truth or comparing identities."""
    if method not in ("distance", "single-hop", "multihop", "edge-summary"):
        return "unreadable: unknown method", (None,) * length
    try:
        return "read", blind_file_read(structure, method, length, config, key=key)
    except (KeyError, ValueError, OSError, subprocess.SubprocessError) as exc:
        return "unreadable: " + str(exc), (None,) * length


def challenge_detail(reference, challenged, key, length, config, scoring=None):
    """Describe channel changes and coordinate loss after a blind read."""
    before = channels(reference, key, config.site_policy)[:length]
    try:
        after = channels(challenged, key, config.site_policy)[:length]
    except (KeyError, ValueError):
        after = ()
    ref_keys = {a.key for a in reference.atoms}
    new_keys = {a.key for a in challenged.atoms}
    try:
        distance = displacement(reference, challenged if scoring is None else scoring)
    except ValueError:
        distance = {"rmsd": None, "max_displacement": None}
    return {"channel_reassignments": sum(a != b for a, b in zip(before, after)),
            "channels_lost": max(0, len(before) - len(after)),
            "missing_atoms": len(ref_keys - new_keys),
            "extra_atoms": len(new_keys - ref_keys), **distance}


def summarize(rows):
    """Summarize within protein, preserving the conditional nature of key draws."""
    grouped = defaultdict(list)
    for row in rows:
        grouped[(row["protein"], row["method"], row["payload"],
                 row["control"], row["challenge"])].append(row)
    result = []
    for (protein, method, payload, control, challenge), group in sorted(grouped.items()):
        readable = [r for r in group if r["status"] == "read"]
        decisions = [(t, y) for r in readable for t, y in zip(r["target"], r["observed"])
                     if y is not None]
        matches = sum(r["exact"] for r in group)
        complete = sum(None not in r["observed"] for r in readable)
        row = dict(protein=protein, method=method, payload=payload, control=control,
            challenge=challenge, attempts=len(group), readable=len(readable),
            complete=complete, matches=matches, unconditional_match=matches / len(group),
            readable_match=matches / len(readable) if readable else None,
            complete_match=matches / complete if complete else None,
            decided=len(decisions), errors=sum(t != y for t, y in decisions),
            erasures=sum(len(r["target"]) for r in readable) - len(decisions),
            one_fraction=sum(y for _, y in decisions) / len(decisions) if decisions else None)
        if control in ("unmarked-wrong-key", "marked-wrong-key"):
            row["conditional_key_draw_upper_95"] = binomial_upper(matches, len(group))
            row["uncertainty_unit"] = "key draws on this fixed protein and copy; assumes independent draws"
        if len(group[0]["target"]) > 1:
            trials = [Trial(protein, method, challenge, tuple(r["target"]),
                            tuple(r["observed"]), True, control) for r in group]
            row["bit_covariance"] = bit_dependence(trials)
        result.append(row)
    return result


def run(study_file: Path, *, wrong_keys: int = 32, seed: int = 41,
        repack: bool = False) -> dict:
    if wrong_keys < 1:
        raise ValueError("at least one wrong key required")
    study = json.loads(study_file.read_text())
    config = ProtocolConfig(**study["config"])
    key = bytes.fromhex(study["key_hex"])
    rows = []
    omissions = []
    read_cache = {}
    retained = []
    def prime(structure, requests):
        # Keep objects alive while their identity is used in the cache.
        retained.append(structure)
        pending = list(dict.fromkeys((key_, method_, length_) for key_, method_, length_ in requests
                       if (id(structure), key_, method_, length_) not in read_cache))
        if not pending:
            return
        np.random.default_rng(seed).shuffle(pending)
        try:
            results = blind_batch_read(structure, [(k, m, n, config) for k, m, n in pending])
            if len(results) != len(pending):
                raise ValueError("reader response count differs")
            for (k, m, n), observed in zip(pending, results, strict=True):
                read_cache[id(structure), k, m, n] = "read", observed
        except (KeyError, ValueError, OSError, subprocess.SubprocessError):
            # Preserve individual failures if a batch fails.
            for k, m, n in pending:
                read_cache[id(structure), k, m, n] = inspect_read(structure, k, m, n, config)
    # Predictions are obtained using only a structure, key and public protocol.
    # Truth is attached after each reader call.
    def record(protein, method, payload, target, control, challenge, structure,
               reader_key=key, detail=None, seed_id=None):
        cache_key = (id(structure), reader_key, method, len(target))
        if cache_key in read_cache:
            status, observed = read_cache[cache_key]
        else:
            status, observed = inspect_read(structure, reader_key, method, len(target), config)
            if control.startswith("unmarked-"):
                read_cache[cache_key] = status, observed
        rows.append(dict(protein=protein, method=method, payload=payload,
            target=list(target), control=control, challenge=challenge, seed=seed_id,
            status=status, observed=list(observed), exact=status == "read" and tuple(observed) == tuple(target),
            detail=detail))
    for protein, info in study["panel"].items():
        read_cache.clear()
        retained.clear()
        source = ROOT / info["source"]
        if hashlib.sha256(source.read_bytes()).hexdigest() != info["sha256"]:
            raise ValueError(f"source digest changed for {protein}")
        original = load_structure(source)
        protein_rows = [r for r in study["results"] if r["protein"] == protein]
        lengths = {(r["method"], len(r["target"])) for r in protein_rows}
        keys = [key] + [wrong_key(key, seed, i) for i in range(wrong_keys)]
        prime(original, [(k, method, n) for k in keys for method, n in lengths])
        # Cache challenged unmarked controls for reuse across methods and targets.
        transformed: dict[str, tuple[Any, Any, str | None]] = {}
        for challenge in TRANSFORMS:
            try:
                changed, rotation, translation = transform(original, challenge)
                transformed[challenge] = (changed, undo_rigid(changed, rotation, translation), None)
            except (ValueError, KeyError, OSError) as exc:
                transformed[challenge] = (None, None, str(exc))
        noisy = {(sigma, s): gaussian_challenge(original, sigma, s)
                 for sigma in SIGMAS for s in ((NOISE_SEEDS[0],) if sigma == 0 else NOISE_SEEDS)}
        for r in protein_rows:
            method, payload, target = r["method"], r["payload"], tuple(r["target"])
            record(protein, method, payload, target, "unmarked-correct-key", "clean", original)
            for index in range(wrong_keys):
                record(protein, method, payload, target, "unmarked-wrong-key", "clean",
                       original, wrong_key(key, seed, index), seed_id=index)
            for challenge, (changed, scored, error) in transformed.items():
                if error:
                    omissions.append(dict(protein=protein, method=method, payload=payload,
                        control="unmarked-correct-key", challenge=challenge, status="unsupported", reason=error))
                    continue
                detail = challenge_detail(original, changed, key, len(target), config, scored)
                record(protein, method, payload, target, "unmarked-correct-key", challenge, changed, detail=detail)
            for (sigma, s), changed in noisy.items():
                challenge = f"noise-{sigma:g}"
                detail = challenge_detail(original, changed, key, len(target), config)
                record(protein, method, payload, target, "unmarked-correct-key", challenge,
                       changed, detail=detail, seed_id=s)
            if r["status"] != "written":
                omissions.append(dict(protein=protein, method=method, payload=payload,
                    control="marked-correct-key", challenge="all", status="no-write", reason=r["status"]))
                continue
            path = study_file.parent / "marked" / protein / method / (payload + ".cif")
            marked = load_structure(path)
            embedding = displacement(original, marked)
            prime(marked, [(k, method, len(target)) for k in keys])
            record(protein, method, payload, target, "marked-correct-key", "clean", marked)
            for index in range(wrong_keys):
                record(protein, method, payload, target, "marked-wrong-key", "clean",
                       marked, wrong_key(key, seed, index), seed_id=index)
            # Cross-read both independently written bytes against the other target.
            if payload in ("H", "alternate"):
                for other in protein_rows:
                    if (other["method"] == method and other["payload"] in ("H", "alternate")
                        and other["payload"] != payload and other["status"] == "written"):
                        record(protein, method, payload, tuple(other["target"]),
                               "alternate-against-target", "clean", marked)
            for challenge in TRANSFORMS:
                try:
                    changed, rotation, translation = transform(marked, challenge)
                    scored = undo_rigid(changed, rotation, translation)
                    detail = challenge_detail(marked, changed, key, len(target), config, scored)
                    detail["embedding_distortion"] = embedding
                    record(protein, method, payload, target, "marked-correct-key", challenge,
                           changed, detail=detail)
                except (ValueError, KeyError, OSError) as exc:
                    omissions.append(dict(protein=protein, method=method, payload=payload,
                        control="marked-correct-key", challenge=challenge, status="unsupported", reason=str(exc)))
            for (sigma, s) in noisy:
                changed = gaussian_challenge(marked, sigma, s)
                detail = challenge_detail(marked, changed, key, len(target), config)
                detail["embedding_distortion"] = embedding
                record(protein, method, payload, target, "marked-correct-key",
                       f"noise-{sigma:g}", changed, detail=detail, seed_id=s)
            if repack:
                try:
                    changed, diagnostics = steric_repack(marked, protected_residues(original), seed)
                    detail = challenge_detail(marked, changed, key, len(target), config)
                    detail["embedding_distortion"] = embedding
                    detail["repacking"] = diagnostics
                    record(protein, method, payload, target, "marked-correct-key",
                           "steric-repack-proxy", changed, detail=detail)
                except (ValueError, KeyError, OSError) as exc:
                    omissions.append(dict(protein=protein, method=method, payload=payload,
                        control="marked-correct-key", challenge="steric-repack-proxy",
                        status="unsupported", reason=str(exc)))
    summary = summarize(rows)
    crossings = []
    grouped = defaultdict(list)
    for row in summary:
        if row["control"] == "marked-correct-key" and row["challenge"].startswith("noise-"):
            grouped[(row["protein"], row["method"], row["payload"])].append(
                (float(row["challenge"][6:]), row["unconditional_match"]))
    for (protein, method, payload), points in sorted(grouped.items()):
        crossings.append(dict(protein=protein, method=method, payload=payload,
                              threshold=.8, **first_crossing(points, .8)))
    return dict(scope=study.get("scope", "unspecified"), config=asdict(config), key_hex=key.hex(),
        settings=dict(wrong_keys=wrong_keys, seed=seed, sigmas=SIGMAS, noise_seeds=NOISE_SEEDS,
                      transforms=TRANSFORMS, repack_proxy=repack,
                      zero_match_keys_for_upper_0_01=zero_match_budget(.01)),
        rows=rows, omissions=omissions, summaries=summary, noise_crossings=crossings,
        environment=environment_record(),
        limitations=["Key-draw bounds are conditional on a fixed structure and assume independent draws",
            "Repeated noise seeds are not independent protein samples",
            "Repacking is a greedy chi1 clash-only proxy, not a force-field optimizer",
            "Reader uses an audit-hook subprocess guard, which is not an OS security boundary",
            "Reader inputs are serialized to anonymous coordinate-only CIF at 0.000001 Å"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path, help="development.json with sibling marked directory")
    parser.add_argument("output", type=Path, help="new JSON output file")
    parser.add_argument("--wrong-keys", type=int, default=32)
    parser.add_argument("--seed", type=int, default=41)
    parser.add_argument("--repack", action="store_true", help="run the costly greedy chi1 proxy")
    args = parser.parse_args()
    report = run(args.study, wrong_keys=args.wrong_keys, seed=args.seed, repack=args.repack)
    with args.output.open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(f"Recorded {len(report['rows'])} reads and {len(report['omissions'])} omissions")


if __name__ == "__main__":
    main()
