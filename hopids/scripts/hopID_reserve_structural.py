"""Reserve provisional HopID-S structural holdouts in a custodian account.

Run before development experiments. The caller supplies a predeclared list of
RCSB entry IDs and a seed. Local observed sequences provide only a lower bound
on historical exposure. Independent inventory and access review remain needed.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
from urllib.parse import urlencode

from markgray.hopID.structural_validation import System, canonical, digest, reserve
from markgray.hopID.structural_watermark import load_structure

AMINO = dict(zip(
    "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
    "ARNDCQEGHILKMFPSTWYV",
))


def observed_inventory(roots: list[Path]) -> tuple[list[System], dict]:
    """Index observed polymer chains, deduplicating identical source files."""
    systems = []
    seen = set()
    failures = 0
    files = sorted({p for root in roots for p in root.rglob("*")
                    if p.is_file() and "structural-watermark" not in p.parts
                    and p.suffix.lower() in {".pdb", ".cif", ".mmcif"}})
    for path in files:
        sha = digest(path.read_bytes())
        if sha in seen:
            continue
        seen.add(sha)
        try:
            structure = load_structure(path)
            chains: dict[str, dict[tuple[int, str], str]] = defaultdict(dict)
            for atom in structure.atoms:
                if atom.polymer and atom.key.name == "CA":
                    chains[atom.key.chain][(atom.key.seq, atom.key.insertion)] = AMINO.get(atom.residue, "X")
            if not chains:
                raise ValueError("no polymer chains")
            for chain, residues in chains.items():
                sequence = "".join(residues[k] for k in sorted(residues))
                systems.append(System(f"local:{sha}:{chain}", f"local:{sha}", sequence, sha))
        except (ValueError, KeyError, IndexError, OSError):
            failures += 1
    return systems, {"unique_files": len(seen), "parse_failures": failures,
                     "chain_records": len(systems)}


def fetch(url: str, destination: Path) -> bytes:
    # Capture stderr because URLs disclose candidate identifiers.
    result = subprocess.run(["curl", "--fail", "--silent", "--show-error", "--location",
                             "--max-time", "60", "--output", str(destination), url],
                            capture_output=True, check=False, timeout=65)
    if result.returncode:
        raise RuntimeError("RCSB download failed; inspect network access privately")
    return destination.read_bytes()


def single_sequence_fasta(data: bytes) -> str | None:
    records = []
    for line in data.decode("ascii").splitlines():
        line = line.strip()
        if line.startswith(">"):
            records.append("")
        elif line and records:
            records[-1] += line.upper()
    unique = set(records)
    if len(unique) != 1:
        return None
    seq = unique.pop()
    return seq if seq and set(seq) <= set("ACDEFGHIKLMNPQRSTVWYX") else None


def private_write(path: Path, data: bytes) -> None:
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "wb") as stream:
        stream.write(data)


def discover(staging: Path, seed: str) -> tuple[list[str], bytes]:
    """Snapshot up to 10,000 earliest matching releases, then sample 32 IDs."""
    def terminal(attribute, operator, value):
        return {"type": "terminal", "service": "text",
                "parameters": {"attribute": attribute, "operator": operator, "value": value}}
    request = {
        "query": {"type": "group", "logical_operator": "and", "nodes": [
            terminal("exptl.method", "exact_match", "X-RAY DIFFRACTION"),
            terminal("rcsb_entry_info.resolution_combined", "less_or_equal", 2.5),
            terminal("rcsb_accession_info.initial_release_date", "less", "2025-01-01"),
            terminal("rcsb_entry_info.polymer_entity_count_protein", "equals", 1),
        ]},
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 10000},
                            "sort": [{"sort_by": "rcsb_accession_info.initial_release_date",
                                      "direction": "asc"}]},
    }
    url = "https://search.rcsb.org/rcsbsearch/v2/query?" + urlencode({"json": json.dumps(request)})
    response = json.loads(fetch(url, staging / "search.json"))
    ids = sorted({r["identifier"].upper() for r in response.get("result_set", [])})
    if not ids or any(not re.fullmatch(r"[0-9][A-Z0-9]{3}", s) for s in ids):
        raise RuntimeError("RCSB search returned no valid entry snapshot")
    sampled = sorted(ids, key=lambda s: (digest((seed + "/discovery/" + s).encode()), s))[:32]
    snapshot = canonical({"query": request, "total_count": response.get("total_count"),
                          "ids": ids, "sampled": sampled})
    return sampled, snapshot


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--discover", action="store_true", help="use the frozen RCSB search policy")
    source.add_argument("--candidate-ids", type=Path,
                        help="predeclared RCSB IDs, one per line")
    parser.add_argument("--historical-root", type=Path, action="append", required=True,
                        help="local historical structure directory, repeatable")
    parser.add_argument("--private-directory", type=Path, required=True)
    parser.add_argument("--public-record", type=Path, required=True)
    parser.add_argument("--seed", required=True)
    parser.add_argument("--alignment-version", choices=("v1", "v2"), default="v2")
    args = parser.parse_args()
    if any(not p.is_dir() for p in args.historical_root):
        parser.error("historical roots must exist")
    exposed, audit = observed_inventory(args.historical_root)
    if not exposed:
        parser.error("historical inventory is empty")
    with tempfile.TemporaryDirectory(dir=args.private_directory.parent) as tmp:
        staging = Path(tmp)
        if args.discover:
            ids, snapshot = discover(staging, args.seed)
        else:
            ids = [s.strip().upper() for s in args.candidate_ids.read_text().splitlines() if s.strip()]
            snapshot = canonical({"provided_ids": sorted(ids)})
        if not ids or len(ids) != len(set(ids)) or any(not re.fullmatch(r"[0-9][A-Z0-9]{3}", s) for s in ids):
            parser.error("candidate IDs must be unique four-character RCSB accessions")
        candidates = []
        skipped = 0
        for accession in sorted(ids):
            fasta = fetch(f"https://www.rcsb.org/fasta/entry/{accession}/display", staging / f"{accession}.fasta")
            seq = single_sequence_fasta(fasta)
            if seq is None:
                skipped += 1
                continue
            cif = fetch(f"https://files.rcsb.org/download/{accession}.cif", staging / f"{accession}.cif")
            candidates.append(System(accession, accession, seq, digest(cif)))
        # Exclude historical accession matches as well as sequence matches.
        # Local IDs may be hashes, so sequence screening is essential.
        unique_exposed = list({s.sequence: s for s in exposed}.values())
        result = reserve(candidates, unique_exposed, args.seed, alignment_version=args.alignment_version)
        args.private_directory.mkdir(mode=0o700, exist_ok=False)
        private_write(args.private_directory / "roster.json", canonical(result))
        private_write(args.private_directory / "search-snapshot.json", snapshot)
        for row in result["roster"]:
            accession = row["accession"]
            private_write(args.private_directory / f"{accession}.cif", (staging / f"{accession}.cif").read_bytes())
        public = {k: v for k, v in result.items() if k != "roster"}
        public.update(seed=args.seed, alignment_version=args.alignment_version,
                      timestamp=datetime.now(timezone.utc).isoformat(),
                      inventory_sha256=digest(canonical([s.__dict__ for s in exposed])),
                      search_snapshot_sha256=digest(snapshot),
                      inventory_audit=audit, candidate_count=len(ids), sequence_skips=skipped,
                      independence="provisional; observed chains and local files only, independent exposure audit required")
        private_write(args.public_record, canonical(public))


if __name__ == "__main__":
    main()
