"""Reservation and freeze checks for structural watermark validation."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
from typing import Iterable


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonical(value: object) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


@dataclass(frozen=True)
class System:
    accession: str
    group: str
    sequence: str
    source_sha256: str

    def __post_init__(self) -> None:
        if not self.accession or not self.group or not self.sequence:
            raise ValueError("accession, group and sequence are required")
        if any(c not in "ACDEFGHIKLMNPQRSTVWYX" for c in self.sequence):
            raise ValueError("sequence must use uppercase one-letter amino acids")
        if len(self.source_sha256) != 64 or any(c not in "0123456789abcdef" for c in self.source_sha256):
            raise ValueError("source digest must be lowercase SHA-256")


def related_v1(a: str, b: str, identity: float = 0.30, coverage: float = 0.70) -> bool:
    """Local alignment with linear gap penalty and coverage of the shorter sequence."""
    if not a or not b or not 0 < identity <= 1 or not 0 < coverage <= 1:
        raise ValueError("invalid sequence or threshold")
    if len(a) > len(b):
        return related_v1(b, a, identity, coverage)
    # Each cell carries score, matches, aligned columns and consumed residues.
    previous = [(0, 0, 0, 0)] * (len(b) + 1)
    best = (0, 0, 0, 0)
    for x in a:
        current = [(0, 0, 0, 0)]
        for j, y in enumerate(b, 1):
            s, m, n, c = previous[j - 1]
            match = int(x == y and x != "X")
            diagonal = (s + (2 if match else -1), m + match, n + 1, c + 1)
            s, m, n, c = previous[j]
            vertical = (s - 2, m, n + 1, c + 1)
            s, m, n, c = current[j - 1]
            horizontal = (s - 2, m, n + 1, c)
            cell = max((0, 0, 0, 0), diagonal, vertical, horizontal)
            current.append(cell)
            if cell[0] > best[0]:
                best = cell
        previous = current
    _, matches, columns, consumed_a = best
    # Track coverage of a by running with a as the shorter sequence.
    return bool(columns and matches / columns >= identity and consumed_a / len(a) >= coverage)


def related(a: str, b: str, identity: float = 0.30, coverage: float = 0.70) -> bool:
    """Conservative screen combining local and end-free global alignments."""
    if related_v1(a, b, identity, coverage):
        return True
    if len(a) > len(b):
        a, b = b, a
    # Align the complete shorter sequence to a substring of the longer one.
    # Track paired positions separately from gaps for the coverage criterion.
    previous = [(0, 0, 0, 0)] * (len(b) + 1)
    for i, x in enumerate(a, 1):
        current = [(-2 * i, 0, 0, i)]
        for j, y in enumerate(b, 1):
            score, matches, paired, columns = previous[j - 1]
            match = int(x == y and x != "X")
            diagonal = (score + (2 if match else -1), matches + match, paired + 1, columns + 1)
            score, matches, paired, columns = previous[j]
            vertical = (score - 2, matches, paired, columns + 1)
            score, matches, paired, columns = current[j - 1]
            horizontal = (score - 2, matches, paired, columns + 1)
            current.append(max(diagonal, vertical, horizontal))
        previous = current
    for _, matches, paired, columns in previous:
        if columns and matches / columns >= identity and paired / len(a) >= coverage:
            return True
    return False


def reserve(candidates: Iterable[System], exposed: Iterable[System], seed: str, count: int = 4,
            alignment_version: str = "v2") -> dict:
    """Select without evaluating capacity. Caller must independently audit the exposure inventory."""
    if count < 1 or not seed:
        raise ValueError("positive count and predeclared seed required")
    if alignment_version not in ("v1", "v2"):
        raise ValueError("unknown alignment version")
    compare = related_v1 if alignment_version == "v1" else related
    candidates, exposed = list(candidates), list(exposed)
    if len({s.accession for s in candidates}) != len(candidates):
        raise ValueError("duplicate candidate accession")
    selected: list[System] = []
    exclusions: dict[str, int] = {}
    for item in sorted(candidates, key=lambda s: (digest((seed + "\0" + s.accession).encode()), s.accession)):
        reason = None
        if any(item.accession == s.accession or item.group == s.group for s in exposed):
            reason = "exposed_group"
        elif any(compare(item.sequence, s.sequence) for s in exposed):
            reason = "exposed_sequence"
        elif any(item.group == s.group or compare(item.sequence, s.sequence) for s in selected):
            reason = "selected_group"
        elif len(selected) >= count:
            reason = "roster_full"
        if reason:
            exclusions[reason] = exclusions.get(reason, 0) + 1
        else:
            selected.append(item)
    roster = [asdict(s) for s in selected]
    return {"roster": roster, "commitment": digest(canonical(roster)), "exclusions": exclusions,
            "requested": count, "shortfall": count - len(roster),
            "independence": "requires independent inventory and access audit"}


def freeze(protocol: dict, files: Iterable[Path], roster_commitment: str) -> dict:
    """Commit public protocol and file contents before revealing the roster."""
    paths = sorted(map(Path, files), key=str)
    return {"timestamp": datetime.now(timezone.utc).isoformat(), "protocol": protocol,
            "files": {str(p): digest(p.read_bytes()) for p in paths},
            "roster_commitment": roster_commitment}


def verify_freeze(record: dict, roster: dict, released_at: str, root: Path = Path(".")) -> None:
    if datetime.fromisoformat(record["timestamp"]) >= datetime.fromisoformat(released_at):
        raise ValueError("protocol must be frozen before release")
    if digest(canonical(roster["roster"])) != record["roster_commitment"]:
        raise ValueError("roster commitment mismatch")
    for name, expected in record["files"].items():
        if digest((root / name).read_bytes()) != expected:
            raise ValueError(f"frozen file changed: {name}")
    if roster["shortfall"]:
        raise ValueError("incomplete roster")


def summarize_groups(rows: list[dict]) -> dict:
    """Count all scheduled groups, including failed writes and missing results."""
    groups = [r["group"] for r in rows]
    if len(set(groups)) != len(groups):
        raise ValueError("one primary result per group required")
    for row in rows:
        if row["exact"] and not row["written"]:
            raise ValueError("an unwritten payload cannot be recovered")
    n = len(rows)
    written = sum(bool(r["written"]) for r in rows)
    exact = sum(bool(r["exact"]) for r in rows)
    return {"groups": n, "written": written, "exact": exact,
            "end_to_end": exact / n if n else None,
            "conditional_recovery": exact / written if written else None}


def main() -> None:
    import argparse
    import os

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inventory", type=Path, help="JSON with candidates and exposed systems")
    parser.add_argument("private_directory", type=Path)
    parser.add_argument("public_record", type=Path)
    parser.add_argument("--seed", required=True, help="predeclared selection seed")
    args = parser.parse_args()
    data = json.loads(args.inventory.read_text())
    result = reserve((System(**r) for r in data["candidates"]),
                     (System(**r) for r in data["exposed"]), args.seed)
    # The caller must run this command in an independently controlled account.
    # Exclusive creation prevents an accidental replacement of a committed roster.
    args.private_directory.mkdir(mode=0o700, parents=False, exist_ok=False)
    private_file = args.private_directory / "roster.json"
    fd = os.open(private_file, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "wb") as stream:
        stream.write(canonical(result))
    public = {k: v for k, v in result.items() if k != "roster"}
    public.update(seed=args.seed, timestamp=datetime.now(timezone.utc).isoformat(),
                  inventory_sha256=digest(args.inventory.read_bytes()))
    with args.public_record.open("xb") as stream:
        stream.write(canonical(public))


if __name__ == "__main__":
    main()
