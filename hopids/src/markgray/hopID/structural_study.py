"""Run the development-only HopID-S study on archived coordinate inputs.

Usage: python -m markgray.hopID.structural_study OUTPUT_DIRECTORY
The output directory must be new. Results are exploratory, including failures.
"""
from __future__ import annotations

from dataclasses import asdict, is_dataclass
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
from typing import Any

from .structural_watermark import (
    enumerate_variants, load_structure, protected_residues, validate_variant,
)
from .structural_protocol import (
    ProtocolConfig, byte_bits, channels, channel_value, encode_payload, path_measurements,
    quantize, read_payload,
)
from .structural_evaluation import (
    Trial, control_trials, displacement, environment_record, evaluate_challenge,
    exchange, gaussian_challenge, matched_contrast, summarize_trials, write_coordinates,
)
from .structural_provenance import report_provenance, status_counts

ROOT = Path(__file__).resolve().parents[3]
PANEL = {
    "1HRC": "reports/hopID/ticket-68/evidence/t63-development-panel-v2/originals/1HRC.pdb",
    "1JZF": "reports/hopID/ticket-169/structures/1jzf.cif",
    "1UBQ": "reports/hopID/ticket-68/evidence/t63-development-panel-v2/originals/1UBQ.pdb",
    "4ZAU": "reports/hopID/ticket-68/evidence/t63-development-panel-v2/originals/4ZAU.pdb",
    "AF-P00914-F1": "reports/hopID/ticket-184/predictions/AF-P00914-F1-model_v6.cif",
}
KEY = b"HopID-S-development-disposable-v1"
METHODS = ("distance", "single-hop", "multihop")
TARGETS = {"1bit": (0,), "1bit-alt": (1,), "4bit": (0, 1, 0, 0),
           "4bit-alt": (1, 0, 1, 1), "H": byte_bits(b"H"), "alternate": byte_bits(b"A")}


def blind_file_read(structure, method: str, bits: int,
                    config: ProtocolConfig = ProtocolConfig(), *, key: bytes = KEY) -> tuple[int | None, ...]:
    """Run a separate reader with an anonymously named coordinate-only file."""
    return blind_batch_read(structure, [(key, method, bits, config)])[0]


def blind_batch_read(structure, requests: list[tuple[bytes, str, int, ProtocolConfig]]
                     ) -> list[tuple[int | None, ...]]:
    """Read public requests for one anonymous coordinate file in a restricted process."""
    with tempfile.TemporaryDirectory(prefix="hopid-s-reader-") as temporary:
        path = Path(temporary) / "coordinates.cif"
        write_coordinates(structure, path, "cif", precision=6, order_seed=23)
        env = {"PYTHONPATH": str(ROOT / "src"), "PYTHONNOUSERSITE": "1",
               "PYTHONDONTWRITEBYTECODE": "1", "PATH": os.defpath}
        public = [{"key_hex": key.hex(), "method": method, "bits": bits, "config": asdict(config)}
                  for key, method, bits, config in requests]
        result = subprocess.run(
            [sys.executable, "-P", "-m", "markgray.hopID.structural_reader", path.name, "--batch"],
            cwd=temporary, env=env, input=json.dumps(public), capture_output=True, text=True, check=True)
        return [tuple(bits) for bits in json.loads(result.stdout)]


def run_development(output: Path, panel: dict[str, str] | None = None,
                    scope: str = "development only; virtual geometry descriptors",
                    config: ProtocolConfig = ProtocolConfig()) -> dict:
    """Run fixed-key trials. The caller controls the panel and any release gate."""
    run_started = time.monotonic()
    panel = PANEL if panel is None else panel
    output.mkdir(parents=True, exist_ok=False)
    rows, trials, catalogue, controls, measurements = [], [], {}, [], []
    for protein, relative in panel.items():
        started = time.monotonic()
        path = ROOT / relative
        original = load_structure(path)
        protected = protected_residues(original)
        ordered = channels(original, KEY, config.site_policy)
        selected = {c.mobile.residue_key for c in ordered[:8]}
        all_residues = {a.key.residue_key for a in original.atoms if a.polymer}
        # The search is restricted to the eight publicly ordered slots. Other
        # residues are frozen during candidate generation.
        variants = tuple(enumerate_variants(original, protected | (all_residues - selected)))
        catalogue[protein] = {
            "source": relative, "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "atoms": len(original.atoms), "protected_residues": len(protected),
            "candidate_channels": len(ordered), "sampled_slots": len(selected),
            "candidate_variants": len(variants),
        }
        for method in METHODS:
            step = config.path_step if method == "multihop" else config.distance_step
            reachable = []
            for channel in ordered[:8]:
                residue = channel.mobile.residue_key
                choices = [original]
                for variant in variants:
                    if variant is original:
                        continue
                    # Each candidate changes exactly one residue.
                    if any(a.key.residue_key == residue and a.xyz != b.xyz
                           for a, b in zip(variant.atoms, original.atoms, strict=True)):
                        if validate_variant(original, variant, protected)["accepted"]:
                            choices.append(variant)
                bins = set()
                for choice in choices:
                    try:
                        q = quantize(channel_value(choice, channel, method, config),
                                     step, config.minimum_margin)
                        if q.bit is not None:
                            bins.add(q.bit)
                    except KeyError:
                        pass
                reachable.append(sorted(bins))
            catalogue[protein][method + "_slot_reachability"] = reachable
            results = {}
            for label, bits in TARGETS.items():
                write = encode_payload(original, KEY, method, bits, variants, config, protected)
                result: dict[str, Any] = {"protein": protein, "method": method, "payload": label,
                          "target": bits, "status": write.reason,
                          "slots": [asdict(s) for s in write.slots]}
                results[label] = write
                if write.structure is None:
                    trials.append(Trial(protein, method, "clean", bits, (), False))
                    rows.append(result)
                    continue
                marked = write.structure
                observed = blind_file_read(marked, method, len(bits), config)
                trials.append(Trial(protein, method, "clean", bits, observed, True))
                result["distortion"] = displacement(original, marked)
                result["geometry"] = validate_variant(original, marked, protected)
                if method == "multihop":
                    from .structural_protocol import channels as select_channels
                    result["paths"] = [asdict(path_measurements(marked, c, config))
                                       for c in select_channels(marked, KEY, config.site_policy)[:len(bits)]]
                dest = output / "marked" / protein / method
                dest.mkdir(parents=True, exist_ok=True)
                write_coordinates(marked, dest / (label + ".cif"), "cif", precision=6)
                with tempfile.TemporaryDirectory() as temp:
                    for fmt, precision, rigid in (("pdb", 3, None), ("cif", 3, None),
                                                  ("cif", 6, 17)):
                        challenge = f"{fmt}-{precision}" + ("-rigid" if rigid else "")
                        try:
                            exchanged, rotation, translation = exchange(
                                marked, temp, fmt, precision=precision,
                                order_seed=23, rigid_seed=rigid)
                            scored = None
                            if rigid is not None:
                                from .structural_evaluation import undo_rigid
                                scored = undo_rigid(exchanged, rotation, translation)
                            t, detail = evaluate_challenge(protein, method, bits, marked,
                                exchanged, KEY, challenge + "/" + label, config, scored)
                            trials.append(t)
                            measurements.append({"protein": protein, "method": method,
                                "payload": label, "challenge": challenge, **detail})
                        except (ValueError, KeyError) as exc:
                            measurements.append({"protein": protein, "method": method,
                                "payload": label, "challenge": challenge, "error": str(exc)})
                            trials.append(Trial(protein, method, challenge + "/" + label,
                                                bits, (None,) * len(bits), True))
                for sigma in (0.01, 0.03, 0.05, 0.10):
                    for seed in range(3):
                        challenged = gaussian_challenge(marked, sigma, seed, "all")
                        challenge = f"noise-{sigma}/seed-{seed}/{label}"
                        t, detail = evaluate_challenge(protein, method, bits, marked,
                            challenged, KEY, challenge, config)
                        trials.append(t)
                        measurements.append({"protein": protein, "method": method,
                            "payload": label, "challenge": challenge, **detail})
                rows.append(result)
            if results["H"].structure is not None and results["alternate"].structure is not None:
                ts = control_trials(protein, method, results["H"].structure, original,
                    results["alternate"].structure, KEY, TARGETS["H"], TARGETS["alternate"],
                    32, 41, config)
                trials.extend(ts)
                controls.append({"protein": protein, "method": method, "status": "run"})
            else:
                controls.append({"protein": protein, "method": method,
                                 "status": "no-run: both bytes must be writable"})
        catalogue[protein]["elapsed_seconds"] = time.monotonic() - started
    contrasts = {}
    for protein in panel:
        def matched_rows(method):
            return [{"pair": r["payload"], "rmsd": r.get("distortion", {}).get("rmsd"),
                     "max_displacement": r.get("distortion", {}).get("max_displacement"),
                     "exact": r["status"] == "written"} for r in rows
                    if r["protein"] == protein and r["method"] == method
                    and r["payload"] in ("H", "alternate")]
        contrasts[protein] = matched_contrast(matched_rows("multihop"),
            matched_rows("distance"), .01, .10)
    report = {"scope": scope,
        "config": asdict(config), "key_hex": KEY.hex(), "panel": catalogue,
        "results": rows, "trials": [asdict(t) for t in trials],
        "aggregates": summarize_trials(trials), "controls": controls,
        "challenge_diagnostics": measurements, "clean_distortion_contrasts": contrasts,
        "environment": environment_record(),
        "provenance": report_provenance(ROOT, panel, run_started,
            seeds={"noise": [0, 1, 2], "exchange_order": 23, "rigid": 17,
                   "controls": 41, "wrong_key_count": 32},
            outcomes={"write_status": status_counts(rows),
                      "challenge_errors": sum("error" in row for row in measurements),
                      "control_status": status_counts(controls)})}
    def serialize(value):
        if is_dataclass(value):
            return asdict(value)
        raise TypeError(f"Cannot serialize {type(value).__name__}")
    (output / "development.json").write_text(
        json.dumps(report, indent=2, allow_nan=False, default=serialize))
    return report


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--site-policy", choices=("keyed-v1", "backbone-clearance-v2"),
                        default="keyed-v1")
    parser.add_argument("--step", type=float, default=.12)
    args = parser.parse_args()
    report = run_development(args.output, config=ProtocolConfig(
        distance_step=args.step, path_step=args.step, site_policy=args.site_policy))
    print(f"Completed {len(report['results'])} development write attempts")


if __name__ == "__main__":
    main()
