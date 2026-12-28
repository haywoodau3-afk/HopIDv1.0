"""Audit the frozen release ledger without changing its classification or results."""
from dataclasses import asdict
import json
from pathlib import Path

from scripts.hopID_reserve_structural import observed_inventory
from markgray.hopID.structural_validation import canonical, digest, related, related_v1


def audit(root: Path) -> dict:
    report = root / "reports/hopID/structural-watermark"
    release = json.loads((report / "validation/release.json").read_text())
    public = json.loads((report / "validation-reservation.json").read_text())
    exposed, counts = observed_inventory([root / "reports/hopID"])
    unique = list({s.sequence: s for s in exposed}.values())
    full_hash = digest(canonical([asdict(s) for s in exposed]))
    dedup_hash = digest(canonical([asdict(s) for s in unique]))
    matches = []
    for system in release["roster"]["roster"]:
        hits = []
        for previous in unique:
            if related(system["sequence"], previous.sequence):
                hits.append({"historical_record": previous.accession,
                    "historical_length": len(previous.sequence),
                    "v1_related": related_v1(system["sequence"], previous.sequence)})
        matches.append({"accession": system["accession"], "matches": hits,
            "matches_with_at_least_30_residues": sum(h["historical_length"] >= 30 for h in hits)})
    return {"full_inventory_matches_commitment": full_hash == public["inventory_sha256"],
        "deduplicated_inventory_matches_commitment": dedup_hash == public["inventory_sha256"],
        "inventory_counts": counts, "sequence_screen": matches,
        "interpretation": "The frozen release compared a deduplicated inventory digest with a full inventory digest. "
            "The v2 screen also permits very short observed chains, making its matches overinclusive. "
            "The length sensitivity is post-release exploration. Independent access history remains unverified. "
            "Retain the original exploratory classification."}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with args.output.open("x") as stream:
        json.dump(audit(Path.cwd()), stream, indent=2)
