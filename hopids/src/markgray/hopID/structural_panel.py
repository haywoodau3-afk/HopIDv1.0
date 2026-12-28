"""Local development panel inventory and reproducible feasibility screen."""
from __future__ import annotations

from dataclasses import asdict
from hashlib import sha256
from pathlib import Path
import argparse
import json
from collections import Counter
from scipy.spatial import cKDTree

from .structural_watermark import CHI1, _cif_loops, _normal, enumerate_variants, load_structure, protected_residues, validate_variant

PANEL = {
    "1HRC": "reports/hopID/ticket-68/evidence/t63-development-panel-v2/originals/1HRC.pdb",
    "1JZF": "reports/hopID/ticket-169/structures/1jzf.cif",
    "1UBQ": "reports/hopID/ticket-68/evidence/t63-development-panel-v2/originals/1UBQ.pdb",
    "4ZAU": "reports/hopID/ticket-68/evidence/t63-development-panel-v2/originals/4ZAU.pdb",
    "AF-P00914-F1": "reports/hopID/ticket-184/predictions/AF-P00914-F1-model_v6.cif",
}
DESCRIPTIONS = {
    "1HRC": "Horse heart cytochrome c",
    "1JZF": "Oxidized azurin with Ru(tpy)(phen) at His83 and Cu",
    "1UBQ": "Ubiquitin, non-metal control",
    "4ZAU": "EGFR kinase with AZD9291; ligand contacts protected",
    "AF-P00914-F1": "AlphaFold v6 prediction, cofactor-free virtual geometry",
}

def protection_reasons(structure):
    reasons = {k: {"deposited covalent or coordination link"} for k in structure.linked_residues}
    ligands = [a for a in structure.atoms if not a.polymer and a.residue not in {"HOH", "WAT", "DOD"}]
    if ligands:
        tree = cKDTree([a.xyz for a in ligands])
        for atom in structure.atoms:
            if atom.polymer:
                distance, _ = tree.query(atom.xyz)
                if distance <= 4.0:
                    reasons.setdefault(atom.key.residue_key, set()).add("within 4 Å of non-water heteroatom")
    return [{"residue": key, "reasons": sorted(value)} for key, value in sorted(reasons.items())]

def source_revision(path):
    if path.suffix.lower() == ".pdb":
        return next((line.strip() for line in path.read_text().splitlines() if line.startswith("REVDAT")), "unknown")
    lines = path.read_text().splitlines()
    rows = list(_cif_loops(lines, "_pdbx_audit_revision_history"))
    return rows[-1] if rows else "AlphaFold model v6" if "model_v6" in path.name else "unknown"

def sequence_mapping(path, structure):
    """Map author residue identifiers to polymer positions, retaining unresolved mappings."""
    lines = path.read_text().splitlines()
    mapping = {}
    if path.suffix.lower() in {".cif", ".mmcif"}:
        for row in _cif_loops(lines, "_atom_site"):
            if not _normal(row.get("label_seq_id", "")):
                continue
            key = (row.get("auth_asym_id", row["label_asym_id"]), int(row["auth_seq_id"]),
                   _normal(row.get("pdbx_PDB_ins_code", "")))
            position = int(row["label_seq_id"])
            if key in mapping and mapping[key] != position:
                raise ValueError("Ambiguous polymer position")
            mapping[key] = position
        return mapping
    # Match observed residue names to SEQRES, counting embeddings to detect ambiguity.
    seqres = {}
    for line in lines:
        if line.startswith("SEQRES"):
            seqres.setdefault(line[11:12].strip(), []).extend(line[19:70].split())
    observed = {}
    for atom in structure.atoms:
        if atom.polymer:
            observed[atom.key.residue_key] = atom.residue
    for chain, sequence in seqres.items():
        keys = sorted(k for k in observed if k[0] == chain)
        # A unique constant author-number offset resolves repeated sequence motifs.
        # Require every observed residue name to agree with SEQRES.
        offsets = set()
        if keys:
            offsets = {keys[0][1] - j for j, name in enumerate(sequence, 1) if name == observed[keys[0]]}
            offsets = {offset for offset in offsets if all(
                not key[2] and 1 <= key[1] - offset <= len(sequence)
                and sequence[key[1] - offset - 1] == observed[key] for key in keys)}
        if len(offsets) == 1:
            offset = offsets.pop()
            mapping.update({key: key[1] - offset for key in keys})
            continue
        ways = [[0] * (len(sequence) + 1) for _ in range(len(keys) + 1)]
        ways[0] = [1] * (len(sequence) + 1)
        for i, key in enumerate(keys, 1):
            for j, name in enumerate(sequence, 1):
                ways[i][j] = min(2, ways[i][j-1] + (ways[i-1][j-1] if observed[key] == name else 0))
        if ways[-1][-1] != 1:
            continue
        i, j = len(keys), len(sequence)
        while i:
            if sequence[j-1] == observed[keys[i-1]] and ways[i-1][j-1]:
                mapping[keys[i-1]] = j
                i -= 1
            j -= 1
    return mapping

def catalogue(root: Path, screen: bool = False, trial_stream=None):
    """Inventory archived inputs. Optional screen evaluates all single chi1 moves."""
    result = {}
    for name, relative in PANEL.items():
        path = root / relative
        structure = load_structure(path)
        protected = protected_residues(structure)
        positions = sequence_mapping(path, structure)
        residues = {(a.key.residue_key, a.residue) for a in structure.atoms if a.polymer}
        eligible = sorted(k for k, residue in residues if residue in CHI1 and k not in protected)
        baseline = validate_variant(structure, structure, protected)
        variants: Counter[str] = Counter()
        distortions = []
        if screen:
            source_atoms = {a.key: a for a in structure.atoms}
            for index, variant in enumerate(enumerate_variants(structure, protected)):
                metrics = validate_variant(structure, variant, protected)
                variants["accepted" if metrics["accepted"] else "rejected"] += 1
                variants.update("reason:" + r for r in metrics["reasons"])
                if metrics["accepted"]:
                    distortions.append(metrics["all_atom_rmsd_angstrom"])
                if trial_stream is not None:
                    moved = sorted({a.key.residue_key for a in variant.atoms if a.xyz != source_atoms[a.key].xyz})
                    metrics["max_displacement_atom"] = asdict(metrics["max_displacement_atom"])
                    trial_stream.write(json.dumps({"protein": name, "trial": index,
                                                   "moved_residues": moved, "metrics": metrics}) + "\n")
        if "max_displacement_atom" in baseline:
            baseline["max_displacement_atom"] = asdict(baseline["max_displacement_atom"])
        result[name] = {
            "source": relative, "sha256": sha256(path.read_bytes()).hexdigest(),
            "description": DESCRIPTIONS[name], "source_revision": source_revision(path),
            "model": "first", "assembly": "deposited asymmetric unit",
            "exposure": "development", "chains": sorted({a.key.chain for a in structure.atoms if a.polymer}),
            "atom_count": len(structure.atoms), "polymer_residues": len(residues),
            "eligible_chi1_residues": eligible, "protected_residues": sorted(protected),
            "protection_reasons": protection_reasons(structure),
            "screen_protocol": "Single chi1 edits, 0 then -5,+5,-10,+10,-15,+15 degrees; residue-key order. No combined edits.",
            "validator": "Heavy-atom overlap >0.6 Å; adjacent polymer residues excluded. Staggered chi1 within 40 degrees. Bond 0.01 Å and angle 1 degree tolerances.",
            "coordination_note": "Deposited 1JZF links include His83 NE2–Ru903 and Cu901 contacts O45, ND1 46, SG112, ND1 117." if name == "1JZF" else None,
            "polymer_positions": [{"author": k, "position": v} for k,v in sorted(positions.items())],
            "unmapped_polymer_residues": sorted(k for k, _ in residues if k not in positions),
            "baseline": baseline, "screen_counts_including_noop": dict(variants) if screen else None,
            "accepted_all_atom_rmsd_range_angstrom": [min(distortions), max(distortions)] if distortions else None,
            "limitations": "Heavy-atom geometry only. Ligand contacts within 4 Å and deposited links are protected; additional functional annotations require review.",
        }
    return result

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--screen", action="store_true")
    parser.add_argument("--trials", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.trials and not args.screen:
        parser.error("--trials requires --screen")
    if args.trials:
        with args.trials.open("w") as stream:
            result = catalogue(args.root, True, stream)
    else:
        result = catalogue(args.root, args.screen)
    args.output.write_text(json.dumps(result, indent=2) + "\n")

if __name__ == "__main__":
    main()
