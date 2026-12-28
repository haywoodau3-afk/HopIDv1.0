"""Build reproducible provenance records for all curated prediction/reference pairs."""

from __future__ import annotations

import csv
import hashlib
from pathlib import Path

from markgray.hopID.source_record import decode_source_record, encode_source_record


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "ticket-184" / "pair-manifest.csv"
METRICS = ROOT / "ticket-185" / "ai-pair-metrics.csv"
OUT = Path(__file__).resolve().parent
KEY = b"hopID-T187-fixed-demo-key"


def main() -> None:
    with MANIFEST.open(newline="") as stream:
        manifest = list(csv.DictReader(stream))
    with METRICS.open(newline="") as stream:
        metrics = {row["pair_id"]: row for row in csv.DictReader(stream)}
    records = OUT / "records"
    records.mkdir(exist_ok=True)
    ledger = []
    for pair in manifest:
        pair_id = pair["pair_id"]
        row = metrics[pair_id]
        source_bytes = (ROOT / pair["prediction_file"]).read_bytes()
        reference_bytes = (ROOT / pair["reference_file"]).read_bytes()
        descriptors = {
            "ca_rmsd_angstrom": float(row["ca_rmsd_angstrom"]),
            "all_atom_rmsd_angstrom": float(row["all_atom_rmsd_angstrom"]),
            "local_rmsd_angstrom": (
                None if not row["local_rmsd_within_8A_of_reference_cofactor_angstrom"]
                else float(row["local_rmsd_within_8A_of_reference_cofactor_angstrom"])
            ),
            "contact_jaccard_8A": float(row["contact_jaccard_8A"]),
            "cofactor_site_geometry": None,
            "measured_or_predicted_rate_per_second": None,
        }
        parameters = {
            "forward_rate_per_second": None,
            "reverse_rate_per_second": None,
            "status": "unavailable: prediction contains protein coordinates only",
        }
        wire = encode_source_record(
            f"HopID pair {pair_id}".encode(),
            source_bytes,
            pair["prediction_id"],
            f"v{pair['model_version']}",
            reference_bytes,
            pair["reference_id"],
            "ticket-187-source-reference-verification",
            descriptors,
            parameters,
            KEY,
        )
        (records / f"{pair_id}.json").write_bytes(wire)
        decoded = decode_source_record(wire, source_bytes, reference_bytes, KEY)
        wrong_source_rejected = False
        wrong_reference_rejected = False
        try:
            decode_source_record(wire, source_bytes + b"x", reference_bytes, KEY)
        except ValueError as error:
            wrong_source_rejected = "source file mismatch" in str(error)
        try:
            decode_source_record(wire, source_bytes, reference_bytes + b"x", KEY)
        except ValueError as error:
            wrong_reference_rejected = "reference file mismatch" in str(error)
        source_hash = hashlib.sha256(source_bytes).hexdigest()
        reference_hash = hashlib.sha256(reference_bytes).hexdigest()
        if decoded.source_sha256 != source_hash or decoded.reference_sha256 != reference_hash:
            raise AssertionError(f"{pair_id}: verified record hash differs from input")
        if not wrong_source_rejected or not wrong_reference_rejected:
            raise AssertionError(f"{pair_id}: altered input was not rejected")
        ledger.append({
            "pair_id": pair_id,
            "source_id": decoded.source_id,
            "source_version": decoded.source_version,
            "source_sha256": source_hash,
            "reference_id": decoded.reference_id,
            "reference_sha256": reference_hash,
            "record_bytes": len(wire),
            "valid_decode": "pass",
            "wrong_source_rejected": "pass",
            "wrong_reference_rejected": "pass",
            "ET_metrics": "unavailable; explicit null fields",
        })
    with (OUT / "record-verification.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(ledger[0]))
        writer.writeheader()
        writer.writerows(ledger)
    print(f"verified {len(ledger)} source/reference records")


if __name__ == "__main__":
    main()
