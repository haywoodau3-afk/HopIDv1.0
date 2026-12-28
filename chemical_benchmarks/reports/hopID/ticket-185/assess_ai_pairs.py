"""Compare AlphaFold v6 coordinates with curated experimental reference CIFs."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
import shlex

import numpy as np

from markgray.hopID.structure_metrics import compare_structure_pair


ROOT = Path(__file__).resolve().parents[1]
PREDICTIONS = ROOT / "ticket-184" / "predictions"
OUTPUT = Path(__file__).resolve().parent / "ai-pair-metrics.csv"


@dataclass(frozen=True)
class Atom:
    group: str
    chain: str
    residue_number: int
    residue_name: str
    atom_name: str
    element: str
    coordinate: np.ndarray
    occupancy: float
    alt_id: str


def atom_rows(path: Path) -> list[Atom]:
    lines = path.read_text().splitlines()
    header: list[str] = []
    values: list[Atom] = []
    for index, line in enumerate(lines):
        if line.strip() == "loop_" and index + 1 < len(lines) and lines[index + 1].lstrip().startswith("_atom_site."):
            cursor = index + 1
            while cursor < len(lines) and lines[cursor].lstrip().startswith("_atom_site."):
                header.append(lines[cursor].strip())
                cursor += 1
            column = {name: column_index for column_index, name in enumerate(header)}
            required = (
                "_atom_site.group_PDB", "_atom_site.type_symbol", "_atom_site.label_atom_id",
                "_atom_site.label_alt_id", "_atom_site.label_comp_id", "_atom_site.label_seq_id",
                "_atom_site.Cartn_x", "_atom_site.Cartn_y", "_atom_site.Cartn_z",
                "_atom_site.occupancy", "_atom_site.auth_asym_id", "_atom_site.label_asym_id",
            )
            if any(name not in column for name in required):
                raise ValueError(f"{path}: atom_site loop is missing required columns")
            chain_column = column["_atom_site.auth_asym_id"]
            cursor = cursor
            while cursor < len(lines):
                row = lines[cursor].strip()
                if row.startswith("#"):
                    break
                if not row:
                    cursor += 1
                    continue
                tokens = shlex.split(row)
                if len(tokens) < len(header) or tokens[0] not in {"ATOM", "HETATM"}:
                    cursor += 1
                    continue
                seq_id = tokens[column["_atom_site.label_seq_id"]]
                if seq_id in {".", "?"}:
                    if tokens[0] == "ATOM":
                        cursor += 1
                        continue
                    seq_id = tokens[column.get("_atom_site.auth_seq_id", column["_atom_site.label_seq_id"])]
                    if seq_id in {".", "?"}:
                        cursor += 1
                        continue
                alt = tokens[column["_atom_site.label_alt_id"]]
                element = tokens[column["_atom_site.type_symbol"]].upper()
                values.append(Atom(
                    group=tokens[column["_atom_site.group_PDB"]],
                    chain=tokens[chain_column],
                    residue_number=int(seq_id),
                    residue_name=tokens[column["_atom_site.label_comp_id"]],
                    atom_name=tokens[column["_atom_site.label_atom_id"]],
                    element=element,
                    coordinate=np.array([
                        float(tokens[column["_atom_site.Cartn_x"]]),
                        float(tokens[column["_atom_site.Cartn_y"]]),
                        float(tokens[column["_atom_site.Cartn_z"]]),
                    ]),
                    occupancy=float(tokens[column["_atom_site.occupancy"]]),
                    alt_id="" if alt in {".", "?"} else alt,
                ))
                cursor += 1
            return values
    raise ValueError(f"{path}: no atom_site loop found")


def choose_atoms(atoms: list[Atom], chain: str, group: str) -> dict[tuple[int, str], Atom]:
    selected: dict[tuple[int, str], Atom] = {}
    for atom in atoms:
        if atom.chain != chain or atom.group != group or atom.element in {"H", "D"}:
            continue
        key = (atom.residue_number, atom.atom_name)
        prior = selected.get(key)
        preference = {"": 2, "A": 1}.get(atom.alt_id, 0)
        prior_preference = {"": 2, "A": 1}.get(prior.alt_id, 0) if prior else -1
        if prior is None or (atom.occupancy, preference) > (prior.occupancy, prior_preference):
            selected[key] = atom
    return selected


def compare_pair(pair: dict[str, str]) -> dict[str, str]:
    ref_path = ROOT / pair["reference_file"]
    pred_path = ROOT / pair["prediction_file"]
    reference = choose_atoms(atom_rows(ref_path), pair["reference_chain"], "ATOM")
    prediction = choose_atoms(atom_rows(pred_path), "A", "ATOM")
    shift = int(pair["prediction_minus_reference_label_seq"])
    common_keys = sorted(key for key in reference if (key[0] + shift, key[1]) in prediction)
    common = [(reference[key], prediction[(key[0] + shift, key[1])]) for key in common_keys]
    if not common:
        raise ValueError(f"{pair['pair_id']}: no mapped protein atoms")
    mismatches = sum(ref_atom.residue_name != pred_atom.residue_name for ref_atom, pred_atom in common)
    if mismatches:
        raise ValueError(f"{pair['pair_id']}: mapped component names differ for {mismatches} atoms")
    reference_coordinates = np.array([ref_atom.coordinate for ref_atom, _ in common])
    prediction_coordinates = np.array([pred_atom.coordinate for _, pred_atom in common])
    ca_indices = [index for index, (ref_atom, _) in enumerate(common) if ref_atom.atom_name == "CA"]
    if len(ca_indices) < 3:
        raise ValueError(f"{pair['pair_id']}: fewer than three matched C-alpha atoms")

    reference_all = atom_rows(ref_path)
    ligand = [
        atom.coordinate for atom in reference_all
        if atom.chain == pair["reference_chain"] and atom.group == "HETATM"
        and atom.element not in {"H", "D"}
        and atom.residue_name not in {"HOH", "WAT"}
        and atom.residue_name not in {"ACE"}
    ]
    local_indices: list[int] = []
    if ligand:
        ligand_coordinates = np.array(ligand)
        local_indices = [
            index for index, (ref_atom, _) in enumerate(common)
            if float(np.min(np.linalg.norm(ligand_coordinates - ref_atom.coordinate, axis=1))) <= 8.0
        ]
    metrics = compare_structure_pair(
        reference_coordinates,
        prediction_coordinates,
        ca_indices=ca_indices,
        local_indices=local_indices or None,
        contact_cutoff_angstrom=8.0,
    )
    return {
        "pair_id": pair["pair_id"],
        "accession": pair["accession"],
        "reference_id": pair["reference_id"],
        "reference_chain": pair["reference_chain"],
        "matched_residues": str(len(ca_indices)),
        "reference_ca_coverage": f"{len(ca_indices)}/{pair['reference_expected_residues']}",
        "matched_heavy_atoms": str(metrics.matched_atom_count),
        "prediction_minus_reference_label_seq": str(shift),
        "ca_rmsd_angstrom": f"{metrics.ca_rmsd_angstrom:.6f}",
        "all_atom_rmsd_angstrom": f"{metrics.all_atom_rmsd_angstrom:.6f}",
        "local_rmsd_within_8A_of_reference_cofactor_angstrom": "" if metrics.local_rmsd_angstrom is None else f"{metrics.local_rmsd_angstrom:.6f}",
        "contact_jaccard_8A": "" if metrics.contact_jaccard is None else f"{metrics.contact_jaccard:.6f}",
        "cofactor_site_geometry": "unavailable; AlphaFold model has no cofactor coordinates",
        "comparison_scope": pair["scope"],
    }


def main() -> None:
    with (ROOT / "ticket-184" / "pair-manifest.csv").open(newline="") as stream:
        pairs = list(csv.DictReader(stream))
    results = [compare_pair(pair) for pair in pairs]
    with OUTPUT.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)
    print(f"wrote {len(results)} mapped pairs to {OUTPUT}")


if __name__ == "__main__":
    main()
