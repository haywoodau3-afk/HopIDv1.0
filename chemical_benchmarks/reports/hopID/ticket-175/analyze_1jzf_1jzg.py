"""Replay the matched 1JZF/1JZG geometry comparison with the public API."""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from markgray.hopID.structure_metrics import compare_structure_pair


ROOT = Path(__file__).resolve().parents[3]
STRUCTURES = ROOT / "reports/hopID/ticket-169/structures"
OUTPUT = Path(__file__).with_name("pair-metrics.csv")


def atom_records(path: Path) -> tuple[dict[tuple[str, str, str, str], tuple[float, str, str, np.ndarray]], dict[str, np.ndarray]]:
    polymer: dict[tuple[str, str, str, str], tuple[float, str, str, np.ndarray]] = {}
    metals: dict[str, np.ndarray] = {}
    for line in path.read_text().splitlines():
        if not (line.startswith("ATOM ") or line.startswith("HETATM")):
            continue
        fields = line.split()
        if len(fields) < 21 or fields[20] != "1":
            continue
        group = fields[0]
        atom_name = fields[3]
        alt_id = fields[4]
        component = fields[5]
        insertion_code = fields[9]
        author_sequence = fields[16]
        author_chain = fields[18]
        occupancy = float(fields[13])
        xyz = np.asarray([float(value) for value in fields[10:13]], dtype=float)
        if group == "ATOM":
            key = (author_chain, author_sequence, insertion_code, atom_name)
            candidate = (occupancy, alt_id, component, xyz)
            current = polymer.get(key)
            if current is None or (occupancy, alt_id) > (current[0], current[1]):
                polymer[key] = candidate
        elif component in {"CU", "CU1", "RTB"} and atom_name in {"CU", "RU"}:
            metal_name = "CU" if atom_name == "CU" else "RU"
            metals[metal_name] = xyz
    return polymer, metals


def main() -> None:
    reference_atoms, reference_metals = atom_records(STRUCTURES / "1jzf.cif")
    model_atoms, model_metals = atom_records(STRUCTURES / "1jzg.cif")
    common_keys = sorted(
        set(reference_atoms) & set(model_atoms),
        key=lambda key: (key[0], int(key[1]), key[2], key[3]),
    )
    reference = np.asarray([reference_atoms[key][3] for key in common_keys])
    model = np.asarray([model_atoms[key][3] for key in common_keys])
    ca_indices = [index for index, key in enumerate(common_keys) if key[3] == "CA"]
    reference_site_pair = np.asarray([reference_metals["CU"], reference_metals["RU"]])
    model_site_pair = np.asarray([model_metals["CU"], model_metals["RU"]])
    local_indices = [
        index
        for index, coordinate in enumerate(reference)
        if min(
            np.linalg.norm(coordinate - reference_site_pair[0]),
            np.linalg.norm(coordinate - reference_site_pair[1]),
        ) <= 8.0
    ]
    reference_coordination = np.asarray(
        [
            reference_atoms[("A", "45", "?", "O")][3],
            reference_metals["CU"],
            reference_atoms[("A", "112", "?", "SG")][3],
        ]
    )
    model_coordination = np.asarray(
        [
            model_atoms[("A", "45", "?", "O")][3],
            model_metals["CU"],
            model_atoms[("A", "112", "?", "SG")][3],
        ]
    )
    result = compare_structure_pair(
        reference,
        model,
        ca_indices=ca_indices,
        local_indices=local_indices,
        reference_site_pair=reference_site_pair,
        model_site_pair=model_site_pair,
        reference_coordination_triplet=reference_coordination,
        model_coordination_triplet=model_coordination,
        contact_cutoff_angstrom=8.0,
    )
    row = {
        "reference": "1JZF",
        "model": "1JZG",
        "matched_polymer_atoms": result.matched_atom_count,
        "ca_atoms": len(ca_indices),
        "local_atoms_within_8A_of_either_metal": len(local_indices),
        "all_atom_rmsd_angstrom": result.all_atom_rmsd_angstrom,
        "ca_rmsd_angstrom": result.ca_rmsd_angstrom,
        "local_rmsd_angstrom": result.local_rmsd_angstrom,
        "ca_contact_jaccard_cutoff_8A_sep_gt_3": result.contact_jaccard,
        "reference_cu_ru_distance_angstrom": result.reference_site_distance_angstrom,
        "model_cu_ru_distance_angstrom": result.model_site_distance_angstrom,
        "cu_ru_distance_change_angstrom": result.site_distance_change_angstrom,
        "reference_gly45_o_cu_cys112_s_angle_degrees": result.reference_coordination_angle_degrees,
        "model_gly45_o_cu_cys112_s_angle_degrees": result.model_coordination_angle_degrees,
        "absolute_log10_rate_ratio": "not_available_same_kinetic_record",
    }
    with OUTPUT.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row))
        writer.writeheader()
        writer.writerow(row)
    print(OUTPUT)


if __name__ == "__main__":
    main()
