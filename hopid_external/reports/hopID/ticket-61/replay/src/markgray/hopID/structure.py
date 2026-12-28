"""Public PDB adapters for C-alpha parsing and hypothetical site selection."""

from __future__ import annotations

import math
from typing import Any


def parse_pdb_ca_atoms(pdb_bytes: bytes) -> list[dict[str, Any]]:
    """Parse ordered C-alpha atoms from PDB fixed columns.

    Blank alternate locations take precedence over alternate location A for the
    same residue. Other alternate locations are ignored. The input bytes are
    only read and are never normalized or rewritten.
    """
    try:
        lines = pdb_bytes.decode("ascii").splitlines()
    except UnicodeDecodeError as error:
        raise ValueError("PDB input must contain ASCII bytes") from error

    atoms: dict[tuple[str, int, str], dict[str, Any]] = {}
    for line_number, line in enumerate(lines, start=1):
        if not line.startswith("ATOM  ") or len(line) < 54 or line[12:16].strip() != "CA":
            continue
        altloc = line[16:17].strip()
        if altloc not in {"", "A"}:
            continue
        try:
            chain = line[21:22].strip()
            residue_number = int(line[22:26])
            insertion = line[26:27].strip()
            coordinate = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        except ValueError as error:
            raise ValueError(f"malformed C-alpha PDB record at line {line_number}") from error
        if any(not math.isfinite(value) for value in coordinate):
            raise ValueError(f"non-finite C-alpha coordinate at line {line_number}")

        key = (chain, residue_number, insertion)
        candidate = {
            "chain": chain,
            "residue_number": residue_number,
            "insertion": insertion,
            "coordinate": coordinate,
            "line_number": line_number,
            "altloc": altloc,
        }
        current = atoms.get(key)
        if current is None or (current["altloc"] != "" and altloc == ""):
            atoms[key] = candidate

    return sorted(atoms.values(), key=lambda atom: (
        atom["chain"], atom["residue_number"], atom["insertion"], atom["line_number"]
    ))


def select_nearest_ca_pair(
    pdb_bytes: bytes,
) -> tuple[list[list[float]], dict[str, Any]]:
    """Select the deterministic C-alpha pair nearest 5 A in the 4–6 A window."""
    atoms = parse_pdb_ca_atoms(pdb_bytes)
    candidates = []
    for left_index, left in enumerate(atoms):
        for right in atoms[left_index + 1:]:
            distance = math.dist(left["coordinate"], right["coordinate"])
            if 4.0 <= distance <= 6.0:
                left_id = (left["chain"], left["residue_number"], left["insertion"])
                right_id = (right["chain"], right["residue_number"], right["insertion"])
                candidates.append((
                    abs(distance - 5.0), distance, left_id, right_id, left, right
                ))
    if not candidates:
        raise ValueError("no C-alpha pair lies in the adapter's 4–6 A selection window")

    _, distance, left_id, right_id, left, right = min(
        candidates, key=lambda item: item[:4]
    )
    return [left["coordinate"], right["coordinate"]], {
        "atom_name": "CA",
        "selection_rule": "nearest C-alpha pair to 5 A within 4–6 A, with residue-ID tie-break",
        "residues": [
            {"chain": left_id[0], "residue_number": left_id[1], "insertion": left_id[2]},
            {"chain": right_id[0], "residue_number": right_id[1], "insertion": right_id[2]},
        ],
        "distance_angstrom": distance,
        "interpretation": "actual deposited coordinates used as hypothetical virtual model anchors",
    }
