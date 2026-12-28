"""Coordinate-only structures and conservative heavy-atom chi1 checks."""
from __future__ import annotations
from dataclasses import dataclass, replace
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import math
import shlex
import numpy as np
from scipy.spatial import cKDTree

ResidueKey = tuple[str, int, str]
BACKBONE = frozenset({"N", "CA", "C", "O", "OXT"})
CHI1 = {"SER": ("OG",), "THR": ("OG1", "CG2"), "VAL": ("CG1", "CG2"),
        "LEU": ("CG", "CD1", "CD2"), "ILE": ("CG1", "CG2", "CD1")}
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "SE": 1.90,
       "FE": 1.80, "CU": 1.40, "ZN": 1.39, "MG": 1.73}
COV = {"C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07, "SE": 1.20}

@dataclass(frozen=True, order=True)
class AtomKey:
    chain: str
    seq: int
    name: str
    insertion: str = ""

    @property
    def residue_key(self) -> ResidueKey:
        return self.chain, self.seq, self.insertion

@dataclass(frozen=True)
class Atom:
    key: AtomKey
    residue: str
    element: str
    xyz: tuple[float, float, float]
    polymer: bool

@dataclass(frozen=True)
class Structure:
    atoms: tuple[Atom, ...]
    linked_residues: frozenset[ResidueKey] = frozenset()

def _normal(value):
    return "" if value in {".", "?", " "} else value

def _cif_loops(lines, category):
    i = 0
    while i < len(lines):
        if lines[i].strip() != "loop_":
            i += 1
            continue
        i += 1
        names = []
        while i < len(lines) and lines[i].lstrip().startswith("_"):
            names.append(lines[i].strip().split()[0])
            i += 1
        if not names or not names[0].startswith(category + "."):
            continue
        tokens = []
        while i < len(lines):
            line = lines[i].strip()
            if not line or line.startswith(("#", "_", "data_")) or line == "loop_":
                break
            if line.startswith(";"):
                raise ValueError(f"Multiline text unsupported in {category}")
            tokens.extend(shlex.split(line, comments=False, posix=True))
            i += 1
        if len(tokens) % len(names):
            raise ValueError(f"Malformed {category} loop")
        keys = [n.split(".", 1)[1] for n in names]
        for start in range(0, len(tokens), len(names)):
            yield dict(zip(keys, tokens[start:start + len(names)], strict=True))

def load_structure(path: str | Path) -> Structure:
    """Load first model, resolving alternate conformers by summed occupancy."""
    path = Path(path)
    lines = path.read_text().splitlines()
    rows, links = [], set()
    if path.suffix.lower() in {".cif", ".mmcif"} or any(l.startswith("data_") for l in lines[:3]):
        for row in _cif_loops(lines, "_atom_site"):
            seq = row.get("auth_seq_id", row.get("label_seq_id", ""))
            if seq in {"", ".", "?"}:
                continue
            chain = _normal(row.get("auth_asym_id", row.get("label_asym_id", "")))
            key = AtomKey(chain, int(seq), row.get("auth_atom_id", row["label_atom_id"]),
                          _normal(row.get("pdbx_PDB_ins_code", "")))
            xyz = (float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"]))
            atom = Atom(key, row.get("auth_comp_id", row["label_comp_id"]), row["type_symbol"].upper(), xyz,
                        bool(_normal(row.get("label_seq_id", ""))) or row.get("group_PDB") == "ATOM")
            rows.append((int(row.get("pdbx_PDB_model_num", "1")), atom,
                         _normal(row.get("label_alt_id", "")), float(row.get("occupancy", "1"))))
        for row in _cif_loops(lines, "_struct_conn"):
            if row.get("conn_type_id", "").startswith(("covale", "disulf", "metalc")):
                for p in ("ptnr1", "ptnr2"):
                    seq = row.get(p + "_auth_seq_id", "")
                    if _normal(seq):
                        links.add((_normal(row.get(p + "_auth_asym_id", "")), int(seq),
                                   _normal(row.get("pdbx_" + p + "_PDB_ins_code", ""))))
    else:
        model = 1
        for line in lines:
            record = line[:6].strip()
            if record == "MODEL":
                model = int(line[10:14].strip())
            elif record in {"ATOM", "HETATM"}:
                name = line[12:16].strip()
                element = line[76:78].strip().upper() if len(line) >= 78 else ""
                element = element or name.lstrip("0123456789")[0].upper()
                key = AtomKey(line[21:22].strip(), int(line[22:26]), name, line[26:27].strip())
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                atom = Atom(key, line[17:20].strip(), element, xyz, record == "ATOM")
                rows.append((model, atom, line[16:17].strip(), float(line[54:60].strip() or "1")))
            elif record == "SSBOND":
                links.add((line[15:16].strip(), int(line[17:21]), line[21:22].strip()))
                links.add((line[29:30].strip(), int(line[31:35]), line[35:36].strip()))
            elif record == "LINK":
                links.add((line[21:22].strip(), int(line[22:26]), line[26:27].strip()))
                links.add((line[51:52].strip(), int(line[52:56]), line[56:57].strip()))
    if not rows:
        raise ValueError("No coordinate atoms found")
    first_model = min(r[0] for r in rows)
    groups = defaultdict(list)
    seen = set()
    for model, atom, alt, occupancy in rows:
        if model != first_model or atom.element in {"H", "D"}:
            continue
        identity = (atom.key, alt)
        if identity in seen:
            raise ValueError(f"Duplicate atom in conformer: {identity}")
        seen.add(identity)
        if not all(math.isfinite(x) for x in atom.xyz) or not math.isfinite(occupancy):
            raise ValueError("Nonfinite coordinate or occupancy")
        groups[atom.key.residue_key].append((atom, alt, occupancy))
    selected: list[Atom] = []
    for group in groups.values():
        scores: dict[str, float] = defaultdict(float)
        for _, alt, occ in group:
            if alt:
                scores[alt] += occ
        chosen = min(scores, key=lambda a: (-scores[a], a)) if scores else ""
        by_key = {}
        for atom, alt, _ in group:
            if alt and alt != chosen:
                continue
            if atom.key in by_key:
                raise ValueError(f"Ambiguous blank and alternate atom: {atom.key}")
            by_key[atom.key] = atom
        selected.extend(by_key.values())
    return Structure(tuple(sorted(selected, key=lambda a: a.key)), frozenset(links))

def protected_residues(structure, explicit=(), contact_cutoff=4.0):
    """Protect linked residues and polymer residues near non-water heteroatoms."""
    if contact_cutoff <= 0:
        raise ValueError("Contact cutoff must be positive")
    protected = set(explicit) | set(structure.linked_residues)
    polymer = [a for a in structure.atoms if a.polymer]
    ligands = [a for a in structure.atoms if not a.polymer and a.residue not in {"HOH", "WAT", "DOD"}]
    if polymer and ligands:
        tree = cKDTree([a.xyz for a in ligands])
        distances, _ = tree.query([a.xyz for a in polymer])
        protected.update(a.key.residue_key for a, d in zip(polymer, distances, strict=True) if d <= contact_cutoff)
    return protected

def rotate_chi1(structure, residue_key, degrees):
    """Rotate the complete downstream heavy group about CA-CB."""
    if not math.isfinite(degrees):
        raise ValueError("Angle must be finite")
    atoms = {a.key.name: a for a in structure.atoms if a.key.residue_key == residue_key and a.polymer}
    if not atoms:
        raise ValueError("Missing polymer residue")
    downstream = CHI1.get(next(iter(atoms.values())).residue)
    if downstream is None or not {"N", "CA", "CB", *downstream} <= atoms.keys():
        raise ValueError("Unsupported or incomplete chi1 residue")
    origin = np.array(atoms["CB"].xyz)
    axis = origin - np.array(atoms["CA"].xyz)
    norm = np.linalg.norm(axis)
    if norm < 1e-8:
        raise ValueError("Degenerate rotation axis")
    axis /= norm
    angle = math.radians(degrees)
    changed = []
    for atom in structure.atoms:
        if atom.key.residue_key != residue_key or not atom.polymer or atom.key.name not in downstream or degrees == 0:
            changed.append(atom)
            continue
        v = np.array(atom.xyz) - origin
        r = v * math.cos(angle) + np.cross(axis, v) * math.sin(angle) + axis * np.dot(axis, v) * (1 - math.cos(angle))
        changed.append(replace(atom, xyz=tuple(float(x) for x in origin + r)))
    return replace(structure, atoms=tuple(changed))

def enumerate_variants(structure, protected, step_angles=(0, -5, 5, -10, 10, -15, 15)):
    """Yield no-op and single-residue chi1 edits in stable order."""
    yield structure
    excluded = protected_residues(structure, protected)
    residues = sorted({a.key.residue_key for a in structure.atoms if a.polymer and a.residue in CHI1})
    for key in residues:
        if key in excluded:
            continue
        for angle in step_angles:
            if angle == 0:
                continue
            try:
                yield rotate_chi1(structure, key, angle)
            except ValueError:
                break

def _dihedral(points):
    p = np.asarray(points, dtype=float)
    b0, b1, b2 = p[0] - p[1], p[2] - p[1], p[3] - p[2]
    norm = np.linalg.norm(b1)
    if norm < 1e-10:
        return None
    b1 = b1 / norm
    v, w = b0 - np.dot(b0, b1) * b1, b2 - np.dot(b2, b1) * b1
    if np.linalg.norm(v) * np.linalg.norm(w) < 1e-10:
        return None
    return math.degrees(math.atan2(np.dot(np.cross(b1, v), w), np.dot(v, w)))

def _clashes(atoms):
    """Heavy atom overlap above 0.6 Å, excluding adjacent polymer residues."""
    if len(atoms) < 2:
        return set()
    xyz = np.array([a.xyz for a in atoms])
    result = set()
    for i, j in cKDTree(xyz).query_pairs(4.0):
        a, b = atoms[i], atoms[j]
        if a.key.residue_key == b.key.residue_key:
            continue
        if a.polymer and b.polymer and a.key.chain == b.key.chain and abs(a.key.seq - b.key.seq) <= 1:
            continue
        cutoff = VDW.get(a.element, 1.7) + VDW.get(b.element, 1.7) - 0.6
        if np.linalg.norm(xyz[i] - xyz[j]) < cutoff:
            result.add((a.key, b.key))
    return result

@lru_cache(maxsize=8)
def _topology(atoms):
    """Infer within-residue heavy covalent bonds from reference geometry."""
    by_residue = defaultdict(list)
    for i, atom in enumerate(atoms):
        if atom.polymer:
            by_residue[atom.key.residue_key].append(i)
    bonds, neighbors = [], defaultdict(list)
    for indices in by_residue.values():
        for p, i in enumerate(indices):
            for j in indices[p+1:]:
                a, b = atoms[i], atoms[j]
                if a.element not in COV or b.element not in COV:
                    continue
                d = np.linalg.norm(np.subtract(a.xyz, b.xyz))
                if 0.8 < d <= COV[a.element] + COV[b.element] + 0.35:
                    bonds.append((i, j))
                    neighbors[i].append(j)
                    neighbors[j].append(i)
    angles = [(i, j, k) for j, ns in neighbors.items() for pos, i in enumerate(ns) for k in ns[pos+1:]]
    tree = cKDTree([a.xyz for a in atoms])
    return tuple(bonds), tuple(angles), _clashes(atoms), tree

def _changed_clashes(atoms, coordinates, changed, tree):
    """Search only pairs touching moved atoms against the reference spatial index."""
    result = set()
    for i in changed:
        nearby = set(tree.query_ball_point(coordinates[i], 4.0)) - changed
        nearby.update(changed)
        for j in nearby:
            if i == j or (j in changed and j < i):
                continue
            lo, hi = sorted((i, j))
            a, b = atoms[lo], atoms[hi]
            if a.key.residue_key == b.key.residue_key:
                continue
            if a.polymer and b.polymer and a.key.chain == b.key.chain and abs(a.key.seq - b.key.seq) <= 1:
                continue
            cutoff = VDW.get(a.element, 1.7) + VDW.get(b.element, 1.7) - 0.6
            if np.linalg.norm(coordinates[i] - coordinates[j]) < cutoff:
                result.add((a.key, b.key))
    return result

def _angle(x, i, j, k):
    a, b = x[i] - x[j], x[k] - x[j]
    n = np.linalg.norm(a) * np.linalg.norm(b)
    return math.degrees(math.acos(float(np.clip(np.dot(a, b) / n, -1, 1)))) if n else float("nan")

def validate_variant(original, variant, protected=()):
    """Check matched coordinates in the source frame, with no alignment.

    This heavy-atom screen uses staggered chi1 states within 40 degrees.
    It is a geometric heuristic and does not establish biological function.
    """
    ref = {a.key: a for a in original.atoms}
    mov = {a.key: a for a in variant.atoms}
    if len(ref) != len(original.atoms) or len(mov) != len(variant.atoms) or ref.keys() != mov.keys():
        return {"accepted": False, "reasons": ["atom identity mismatch"]}
    keys = sorted(ref)
    atoms = tuple(ref[k] for k in keys)
    x = np.array([ref[k].xyz for k in keys])
    y = np.array([mov[k].xyz for k in keys])
    if not len(keys) or not np.all(np.isfinite(y)) or not np.all(np.isfinite(x)):
        return {"accepted": False, "reasons": ["empty or nonfinite coordinates"]}
    excluded = protected_residues(original, protected)
    reasons, moved = [], set()
    displacement = np.linalg.norm(y - x, axis=1)
    for k, d in zip(keys, displacement, strict=True):
        a, b = ref[k], mov[k]
        if (a.residue, a.element, a.polymer) != (b.residue, b.element, b.polymer):
            reasons.append("atom identity mismatch")
        if d > 1e-8:
            moved.add(k.residue_key)
            if not a.polymer or k.residue_key in excluded or k.name not in CHI1.get(a.residue, ()):
                reasons.append("protected or fixed atom changed")
    rotamers = []
    for residue_key in sorted(moved):
        names = {k.name: k for k in keys if k.residue_key == residue_key}
        residue = ref[next(iter(names.values()))].residue
        downstream = CHI1.get(residue, ())
        if not downstream or not {"N", "CA", "CB", downstream[0]} <= names.keys():
            reasons.append("rotamer unevaluable")
            continue
        angle = _dihedral([mov[names[n]].xyz for n in ("N", "CA", "CB", downstream[0])])
        deviation = None if angle is None else min(abs((angle - c + 180) % 360 - 180) for c in (-60, 60, 180))
        rotamers.append({"residue": residue_key, "chi1_degrees": angle, "deviation_degrees": deviation})
        if deviation is None or deviation > 40:
            reasons.append("unacceptable chi1 rotamer")
    bonds, angles, old_clashes, tree = _topology(atoms)
    changed = {i for i, d in enumerate(displacement) if d > 1e-8}
    # The cached reference index is valid for all unchanged atoms.
    changed_keys = {keys[i] for i in changed}
    affected_old = {pair for pair in old_clashes if pair[0] in changed_keys or pair[1] in changed_keys}
    new_clashes = (old_clashes - affected_old) | _changed_clashes(atoms, y, changed, tree)
    if new_clashes - old_clashes:
        reasons.append("new severe clash")
    bond_deltas = [abs(np.linalg.norm(x[i]-x[j]) - np.linalg.norm(y[i]-y[j]))
                   for i,j in bonds if i in changed or j in changed]
    angle_deltas = [abs(_angle(x,i,j,k) - _angle(y,i,j,k))
                    for i,j,k in angles if i in changed or j in changed or k in changed]
    max_bond, max_angle = float(max(bond_deltas, default=0)), float(max(angle_deltas, default=0))
    if max_bond > 0.01 or max_angle > 1.0 or not math.isfinite(max_angle):
        reasons.append("bond or angle change exceeds tolerance")
    def rmsd(indices):
        return float(np.sqrt(np.mean(displacement[indices] ** 2))) if indices else None
    ca = [i for i,a in enumerate(atoms) if a.polymer and a.key.name == "CA"]
    backbone = [i for i,a in enumerate(atoms) if a.polymer and a.key.name in BACKBONE]
    cofactor = [i for i,a in enumerate(atoms) if not a.polymer and a.residue not in {"HOH", "WAT", "DOD"}]
    largest = int(np.argmax(displacement))
    return {
        "accepted": not reasons, "reasons": sorted(set(reasons)),
        "all_atom_rmsd_angstrom": rmsd(list(range(len(keys)))),
        "ca_rmsd_angstrom": rmsd(ca), "backbone_rmsd_angstrom": rmsd(backbone),
        "cofactor_rmsd_angstrom": rmsd(cofactor),
        "max_displacement_angstrom": float(displacement[largest]), "max_displacement_atom": keys[largest],
        "max_bond_change_angstrom": max_bond, "max_angle_change_degrees": max_angle,
        "reference_clashes": len(old_clashes), "variant_clashes": len(new_clashes),
        "new_severe_clashes": len(new_clashes - old_clashes), "edited_rotamers": rotamers,
    }
