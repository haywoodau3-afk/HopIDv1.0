"""Freeze and release the provisional HopID-S validation panel."""
from __future__ import annotations

import argparse
from dataclasses import asdict
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil

from .structural_benchmark import BenchmarkSettings, run_benchmark
from .structural_protocol import ProtocolConfig, byte_bits, channels
from .structural_study import KEY, ROOT, run_development
from .structural_validation import (
    System, canonical, digest, freeze, related, verify_freeze,
)
from .structural_watermark import enumerate_variants, load_structure, protected_residues


def write_new(path: Path, value: object) -> None:
    with path.open("x") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)


def freeze_protocol(public_path: Path, selection_path: Path, destination: Path) -> dict:
    public = json.loads(public_path.read_text())
    selection = json.loads(selection_path.read_text())["selection"]
    if public["shortfall"] or public["requested"] != 4:
        raise ValueError("four reserved groups required")
    chosen = selection["selected"]
    config = ProtocolConfig(beta=chosen["beta"], distance_step=chosen["step"],
                            path_step=chosen["step"], site_policy="backbone-clearance-v2")
    files = sorted((ROOT / "src/markgray/hopID").glob("structural_*.py"))
    files += [ROOT / "scripts/hopID_reserve_structural.py", ROOT / "pyproject.toml",
              ROOT / "uv.lock", public_path.resolve(), selection_path.resolve()]
    record = freeze({
        "config": asdict(config), "key_hex": KEY.hex(),
        "public_record": str(public_path.resolve().relative_to(ROOT)),
        "primary_target": "H", "alternate_target": "A",
        "selection": selection, "selection_note": "Development-only ranking. Noise performance may tie at zero.",
        "primary_endpoint": "exact byte recovery at sigma 0.03 Å and RMSD budget 0.15 Å",
        "benchmark": {"betas": [config.beta], "steps": [config.path_step],
                      "site_policy": config.site_policy, "repack": True},
        "controls": "32 deterministic wrong keys per marked/unmarked case",
        "interpretation": "provisional structural holdouts; independent exposure audit remains open",
        "release_rule": "one pass, no replacement or retuning",
    }, [p.relative_to(ROOT) for p in files], public["commitment"])
    write_new(destination, record)
    return record


def release(freeze_path: Path, private: Path, output: Path) -> dict:
    record = json.loads(freeze_path.read_text())
    # Verify all public file hashes before opening the private roster.
    for name, expected in record["files"].items():
        if digest((ROOT / name).read_bytes()) != expected:
            raise ValueError(f"frozen file changed: {name}")
    released = datetime.now(timezone.utc).isoformat()
    roster = json.loads((private / "roster.json").read_text())
    verify_freeze(record, roster, released, ROOT)
    if len(roster["roster"]) != 4:
        raise ValueError("four groups required")
    from scripts.hopID_reserve_structural import observed_inventory
    exposed, inventory_audit = observed_inventory([ROOT / "reports/hopID"])
    unique = list({s.sequence: s for s in exposed}.values())
    public_record = json.loads((ROOT / record["protocol"]["public_record"]).read_text())
    snapshot = (private / "search-snapshot.json").read_bytes()
    if digest(snapshot) != public_record["search_snapshot_sha256"]:
        raise ValueError("search snapshot commitment mismatch")
    inventory_digest = digest(canonical([asdict(s) for s in unique]))
    inventory_matches = inventory_digest == public_record["inventory_sha256"]
    selected = [System(**s) for s in roster["roster"]]
    collisions = [(s.accession, "historical") for s in selected
                  if any(related(s.sequence, e.sequence) for e in unique)]
    collisions += [(a.accession, b.accession) for i, a in enumerate(selected)
                   for b in selected[i+1:] if related(a.sequence, b.sequence)]
    for s in selected:
        if digest((private / f"{s.accession}.cif").read_bytes()) != s.source_sha256:
            raise ValueError("reserved source digest mismatch")
    output.mkdir(parents=True, exist_ok=False)
    (output / "search-snapshot.json").write_bytes(snapshot)
    inputs = output / "inputs"
    inputs.mkdir()
    panel = {}
    for s in selected:
        dest = inputs / f"{s.accession}.cif"
        shutil.copyfile(private / dest.name, dest)
        panel[s.accession] = str(dest.relative_to(ROOT))
    write_new(output / "release.json", {"released_at": released, "roster": roster,
        "source_urls": {s.accession: f"https://files.rcsb.org/download/{s.accession}.cif" for s in selected},
        "local_audit": inventory_audit, "inventory_matches_reservation": inventory_matches,
        "sequence_collisions": collisions,
        "independence": "provisional; external exposure history not independently verified",
        "classification": "exploratory" if collisions or not inventory_matches
                          else "provisional structural validation"})
    config = ProtocolConfig(**record["protocol"]["config"])
    scope = ("exploratory validation; local audit failed" if collisions or not inventory_matches
             else "provisional structural validation; virtual geometry descriptors")
    report = run_development(output / "study", panel, scope, config)
    from .structural_controls_run import run as run_controls
    controls = run_controls(output / "study/development.json", wrong_keys=32, seed=41, repack=False)
    write_new(output / "controls.json", controls)
    settings = BenchmarkSettings(betas=(config.beta,), steps=(config.path_step,),
                                 site_policy=config.site_policy, repack=True)
    benchmarks = {}
    for name, path in panel.items():
        original = load_structure(ROOT / path)
        protected = protected_residues(original)
        selected_sites = {c.mobile.residue_key for c in channels(original, KEY, config.site_policy)[:8]}
        residues = {a.key.residue_key for a in original.atoms if a.polymer}
        candidates = tuple(enumerate_variants(original, protected | (residues - selected_sites)))
        benchmarks[name] = run_benchmark(original, KEY, candidates, protected, byte_bits(b"H"), settings)
    write_new(output / "benchmark.json", benchmarks)
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    f = commands.add_parser("freeze")
    f.add_argument("public", type=Path)
    f.add_argument("selection", type=Path)
    f.add_argument("output", type=Path)
    r = commands.add_parser("release")
    r.add_argument("freeze", type=Path)
    r.add_argument("private", type=Path)
    r.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.command == "freeze":
        freeze_protocol(args.public, args.selection, args.output)
    else:
        release(args.freeze, args.private, args.output)


if __name__ == "__main__":
    main()
