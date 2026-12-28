"""Evaluation of digital coordinate marks. Repeated trials are not independent proteins."""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, replace
import hashlib
import json
from pathlib import Path, PurePosixPath
import platform
import zipfile

import numpy as np
from scipy.stats import beta


@dataclass(frozen=True)
class Trial:
    protein: str
    method: str
    challenge: str
    target: tuple[int, ...]
    observed: tuple[int | None, ...]
    written: bool
    control: str = "marked-correct-key"

    def __post_init__(self):
        if not self.target or any(b not in (0, 1) for b in self.target):
            raise ValueError("target must be a nonempty binary tuple")
        if any(b not in (0, 1, None) for b in self.observed):
            raise ValueError("observations must be binary or erased")
        if len(self.observed) not in (0, len(self.target)):
            raise ValueError("observations must be empty or have the target length")
        if not self.written and self.observed:
            raise ValueError("a failed write cannot have a read")


def binomial_upper(matches: int, trials: int, confidence: float = .95) -> float | None:
    """One-sided exact bound for independent Bernoulli trials within a stated unit."""
    if not 0 <= matches <= trials or not 0 < confidence < 1:
        raise ValueError("invalid binomial counts or confidence")
    if trials == 0:
        return None
    if matches == trials:
        return 1.0
    return float(beta.ppf(confidence, matches + 1, trials - matches))


def summarize_trials(trials: list[Trial]) -> list[dict]:
    """Group by protein, method, challenge, control and target length.

    Exact recovery is reported over all attempts, valid writes and complete reads.
    Bit error uses only decided bits.
    """
    groups = defaultdict(list)
    for t in trials:
        groups[t.protein, t.method, t.challenge, t.control, len(t.target)].append(t)
    result = []
    for (protein, method, challenge, control, length), rows in sorted(groups.items()):
        written = sum(t.written for t in rows)
        exact = sum(t.written and t.observed == t.target for t in rows)
        decisions = [(b, y) for t in rows if t.written
                     for b, y in zip(t.target, t.observed or (None,) * length)]
        decided = [(b, y) for b, y in decisions if y is not None]
        errors = sum(b != y for b, y in decided)
        complete = sum(t.written and len(t.observed) == length and None not in t.observed for t in rows)
        result.append(dict(protein=protein, method=method, challenge=challenge,
            control=control, length=length, attempts=len(rows), written=written,
            exact=exact, erasures=len(decisions)-len(decided), decided=len(decided),
            errors=errors, bit_error=errors/len(decided) if decided else None,
            one_fraction=sum(y for _, y in decided)/len(decided) if decided else None,
            unconditional_exact=exact/len(rows), written_exact=exact/written if written else None,
            complete_reads=complete, readable_exact=exact/complete if complete else None))
    return result


def _xyz(value):
    xyz = np.asarray(value, dtype=float)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or not len(xyz) or not np.isfinite(xyz).all():
        raise ValueError("coordinates must be a finite nonempty (n, 3) array")
    return xyz


def noise_coordinates(xyz, sigma: float, seed: int) -> np.ndarray:
    """Isotropic Gaussian noise with sigma in angstrom per Cartesian axis."""
    if not np.isfinite(sigma) or sigma < 0:
        raise ValueError("sigma must be finite and nonnegative")
    xyz = _xyz(xyz)
    return xyz + np.random.default_rng(seed).normal(0, sigma, xyz.shape)


def rigid_coordinates(xyz, seed: int):
    """Return transformed coordinates and the row-vector rotation and translation."""
    xyz = _xyz(xyz)
    rng = np.random.default_rng(seed)
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    q = q @ np.diag(np.where(np.diag(r) < 0, -1., 1.))
    if np.linalg.det(q) < 0:
        q[:, -1] *= -1
    translation = rng.uniform(-20, 20, size=3)
    return xyz @ q + translation, q, translation


def matched_contrast(left: list[dict], right: list[dict], rmsd_tolerance: float,
                     maximum_tolerance: float = float("inf")) -> dict:
    """Paired exact-recovery difference on common realized distortion support.

    Each row carries a unique pair identifier, rmsd and exact. If max_displacement
    is supplied on either side it is required on both sides.
    """
    if rmsd_tolerance < 0 or maximum_tolerance < 0:
        raise ValueError("tolerances must be nonnegative")
    def index(rows):
        result = {r["pair"]: r for r in rows}
        if len(result) != len(rows):
            raise ValueError("duplicate pair")
        return result
    a, b = index(left), index(right)
    pairs = []
    for key in sorted(a.keys() & b.keys(), key=str):
        x, y = a[key], b[key]
        if x.get("rmsd") is None or y.get("rmsd") is None:
            continue
        if abs(x["rmsd"] - y["rmsd"]) > rmsd_tolerance:
            continue
        if "max_displacement" in x or "max_displacement" in y:
            if x.get("max_displacement") is None or y.get("max_displacement") is None:
                continue
            if abs(x["max_displacement"] - y["max_displacement"]) > maximum_tolerance:
                continue
        pairs.append((key, int(bool(x["exact"])) - int(bool(y["exact"]))))
    return dict(matched=len(pairs), unmatched=len(a.keys() | b.keys())-len(pairs),
                difference=sum(d for _, d in pairs)/len(pairs) if pairs else None,
                paired_differences=pairs,
                left_all_exact=sum(bool(r["exact"]) for r in left),
                right_all_exact=sum(bool(r["exact"]) for r in right),
                left_attempts=len(left), right_attempts=len(right))


def _safe_name(name: str) -> bool:
    p = PurePosixPath(name)
    return bool(name) and not p.is_absolute() and ".." not in p.parts and str(p) == name and "\\" not in name


def write_evidence_archive(path, files: dict[str, bytes]) -> None:
    """Write a new archive with SHA-256 manifest. Callers must exclude private keys."""
    if any(not _safe_name(n) or n == "manifest.json" for n in files):
        raise ValueError("unsafe or reserved archive name")
    manifest = {n: hashlib.sha256(data).hexdigest() for n, data in sorted(files.items())}
    with zipfile.ZipFile(path, "x", compression=zipfile.ZIP_DEFLATED) as archive:
        for name, data in sorted(files.items()):
            archive.writestr(name, data)
        archive.writestr("manifest.json", json.dumps(manifest, sort_keys=True, indent=2))


def verify_evidence_archive(path) -> dict:
    with zipfile.ZipFile(path) as archive:
        names = archive.namelist()
        if len(set(names)) != len(names) or any(not _safe_name(n) for n in names):
            raise ValueError("invalid archive entries")
        manifest = json.loads(archive.read("manifest.json"))
        if set(manifest) != set(names) - {"manifest.json"}:
            raise ValueError("manifest entries differ")
        for name, digest in manifest.items():
            if hashlib.sha256(archive.read(name)).hexdigest() != digest:
                raise ValueError(f"checksum mismatch: {name}")
        return {"files": len(manifest), "status": "verified"}


def with_coordinates(structure, xyz):
    """Return a new structure with the same atom identities and ordering."""
    xyz = _xyz(xyz)
    if len(xyz) != len(structure.atoms):
        raise ValueError("coordinate count differs")
    return replace(structure, atoms=tuple(
        replace(atom, xyz=tuple(map(float, point)))
        for atom, point in zip(structure.atoms, xyz)))


def coordinates(structure) -> np.ndarray:
    return _xyz([atom.xyz for atom in structure.atoms])


def gaussian_challenge(structure, sigma: float, seed: int, scope: str = "all"):
    """Use the same atom order and seed for matched arms and unmarked controls."""
    if scope not in ("all", "sidechain"):
        raise ValueError("scope must be all or sidechain")
    xyz = coordinates(structure)
    # Draw in identity order so file reordering cannot change the noise field.
    order = sorted(range(len(structure.atoms)), key=lambda i: (
        structure.atoms[i].key.chain, structure.atoms[i].key.seq,
        structure.atoms[i].key.insertion, structure.atoms[i].key.name))
    perturbed = xyz.copy()
    perturbed[order] = noise_coordinates(xyz[order], sigma, seed)
    if scope == "sidechain":
        for i, atom in enumerate(structure.atoms):
            if not atom.polymer or atom.key.name in {"N", "CA", "C", "O", "OXT"}:
                perturbed[i] = xyz[i]
    return with_coordinates(structure, perturbed)


def displacement(reference, other) -> dict:
    """Unaligned displacement for matching atom identities in the same frame."""
    a = {atom.key: atom.xyz for atom in reference.atoms}
    b = {atom.key: atom.xyz for atom in other.atoms}
    if len(a) != len(reference.atoms) or len(b) != len(other.atoms) or a.keys() != b.keys():
        raise ValueError("structures have different or duplicate atom identities")
    delta = np.linalg.norm(np.asarray([a[k] for k in a]) - np.asarray([b[k] for k in a]), axis=1)
    return dict(rmsd=float(np.sqrt(np.mean(delta ** 2))), max_displacement=float(delta.max()))


def write_coordinates(structure, path, format: str, *, precision: int = 3,
                      order_seed: int | None = None) -> None:
    """Write a coordinate-only PDB or mmCIF file without message metadata."""
    if format not in ("pdb", "cif") or not 0 <= precision <= 8:
        raise ValueError("unsupported format or precision")
    if format == "pdb" and precision != 3:
        raise ValueError("PDB requires three decimal coordinate precision")
    atoms = list(structure.atoms)
    if order_seed is not None:
        np.random.default_rng(order_seed).shuffle(atoms)
    lines = []
    if format == "cif":
        lines = ["data_coordinates", "loop_", "_atom_site.group_PDB", "_atom_site.id",
                 "_atom_site.type_symbol", "_atom_site.label_atom_id",
                 "_atom_site.label_comp_id", "_atom_site.auth_asym_id",
                 "_atom_site.auth_seq_id", "_atom_site.pdbx_PDB_ins_code",
                 "_atom_site.Cartn_x", "_atom_site.Cartn_y", "_atom_site.Cartn_z"]
    def token(s):
        if not s:
            return "."
        if any(c.isspace() for c in s) or s[0] in "_#$;" + chr(39) + chr(34) or s in (".", "?"):
            if "'" not in s:
                return "'" + s + "'"
            if '"' not in s:
                return '"' + s + '"'
            raise ValueError("cannot represent CIF token")
        return s
    for i, atom in enumerate(atoms, 1):
        k = atom.key
        record = "ATOM" if atom.polymer else "HETATM"
        if format == "pdb":
            if (len(k.chain) > 1 or len(k.insertion) > 1 or len(k.name) > 4
                    or len(atom.residue) > 3 or not -999 <= k.seq <= 9999 or i > 99999):
                raise ValueError("identity not representable in PDB")
            xyz = [f"{v:8.3f}" for v in atom.xyz]
            if any(len(v) != 8 for v in xyz):
                raise ValueError("coordinate not representable in PDB")
            name = k.name if len(k.name) == 4 else (" " + k.name).ljust(4)
            lines.append(f"{record:<6}{i:5d} {name:4s} {atom.residue:>3s} "
                         f"{k.chain or ' ':1s}{k.seq:4d}{k.insertion or ' ':1s}   "
                         f"{''.join(xyz)}  1.00  0.00          {atom.element:>2s}")
        else:
            values = [record, str(i), token(atom.element), token(k.name), token(atom.residue),
                      token(k.chain), str(k.seq), token(k.insertion) if k.insertion else "?"]
            values.extend(f"{v:.{precision}f}" for v in atom.xyz)
            lines.append(" ".join(values))
    if format == "pdb":
        lines.append("END")
    else:
        lines.append("#")
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def exchange(structure, directory, format: str, *, precision: int = 3,
             order_seed: int | None = None, rigid_seed: int | None = None):
    """Round-trip through a coordinate-only file. Return structure and scoring transform."""
    from .structural_watermark import load_structure
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    rotation, translation = np.eye(3), np.zeros(3)
    transformed = structure
    if rigid_seed is not None:
        xyz, rotation, translation = rigid_coordinates(coordinates(structure), rigid_seed)
        transformed = with_coordinates(structure, xyz)
    # Filename has no dependence on the payload.
    path = directory / ("coordinates." + format)
    write_coordinates(transformed, path, format, precision=precision, order_seed=order_seed)
    return load_structure(path), rotation, translation


def undo_rigid(structure, rotation, translation):
    """Scoring only. The blind reader must consume the exchanged coordinates."""
    return with_coordinates(structure, (coordinates(structure) - translation) @ rotation.T)


def steric_repack(structure, protected, seed: int = 0):
    """Fixed-backbone greedy chi1 rotamer challenge using a clash-only objective.

    Tests current and ±120 degree chi1 states once per eligible residue. This
    deliberately limited repacker is not a force-field or full rotamer optimizer.
    Unsupported residues are counted and left unchanged.
    """
    from .structural_watermark import protected_residues, rotate_chi1
    from scipy.spatial import cKDTree
    radii = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}
    def residue_id(atom):
        return atom.key.chain, atom.key.seq, atom.key.insertion
    atoms = structure.atoms
    radius = np.array([radii.get(a.element.upper(), 0.) for a in atoms])
    chain = np.array([a.key.chain for a in atoms])
    seq = np.array([a.key.seq for a in atoms])
    insertion = np.array([a.key.insertion for a in atoms])
    def energy(s):
        xyz = coordinates(s)
        pairs = cKDTree(xyz).query_pairs(3.6, output_type="ndarray")
        if not len(pairs):
            return 0.
        i, j = pairs.T
        same_residue = (seq[i] == seq[j]) & (insertion[i] == insertion[j])
        keep = ((chain[i] != chain[j]) | ((np.abs(seq[i]-seq[j]) > 1) & ~same_residue))
        keep &= (radius[i] > 0) & (radius[j] > 0)
        i, j = i[keep], j[keep]
        overlap = np.maximum(0., radius[i] + radius[j] - .4 - np.linalg.norm(xyz[i]-xyz[j], axis=1))
        return float(overlap @ overlap)
    protected = protected_residues(structure, explicit=protected)
    residues = sorted({residue_id(a) for a in structure.atoms if a.polymer} - protected)
    np.random.default_rng(seed).shuffle(residues)
    current = structure
    counts = dict(eligible=0, unsupported=0, changed=0, protected=len(set(protected)))
    score = energy(current)
    for residue in residues:
        options = []
        for angle in (-120., 120.):
            try:
                variant = rotate_chi1(current, residue, angle)
            except ValueError:
                continue
            options.append((energy(variant), angle, variant))
        if not options:
            counts["unsupported"] += 1
            continue
        counts["eligible"] += 1
        best_score, _, best = min(options, key=lambda x: (x[0], x[1]))
        if best_score < score - 1e-12:
            current, score = best, best_score
            counts["changed"] += 1
    return current, {**counts, "final_clash_objective": score,
                     "method": "greedy-chi1-clash-only", "seed": seed}


def first_crossing(points: list[tuple[float, float]], threshold: float) -> dict:
    """Bracket the first observed recovery below a prespecified threshold."""
    if not 0 <= threshold <= 1 or any(not 0 <= y <= 1 for _, y in points):
        raise ValueError("recovery and threshold must be probabilities")
    ordered = sorted(points)
    if len({x for x, _ in ordered}) != len(ordered):
        raise ValueError("duplicate challenge level")
    for i, (x, y) in enumerate(ordered):
        if y < threshold:
            return dict(lower=ordered[i-1][0] if i else None, upper=x, status="observed")
    return dict(lower=ordered[-1][0] if ordered else None, upper=None, status="not observed")


def environment_record() -> dict:
    import scipy
    return {"python": platform.python_version(), "numpy": np.__version__,
            "scipy": scipy.__version__, "platform": platform.platform()}


def zero_match_budget(max_upper: float, confidence: float = .95) -> int:
    """Independent negative trials needed for a zero-match upper bound."""
    import math
    if not 0 < max_upper < 1 or not 0 < confidence < 1:
        raise ValueError("probabilities must lie in (0, 1)")
    return math.ceil(math.log1p(-confidence) / math.log1p(-max_upper))


def control_trials(protein, method, marked, unmarked, alternate, key: bytes,
                   target: tuple[int, ...], alternate_target: tuple[int, ...],
                   wrong_key_count: int, seed: int, config=None) -> list[Trial]:
    """Blindly read controls in randomized order. Truth is applied after reading.

    Wrong-key repetitions on one structure are conditional trials, not independent
    protein samples. Callers must report this distinction in uncertainty estimates.
    """
    from .structural_protocol import ProtocolConfig, read_payload
    if wrong_key_count < 1 or not key or target == alternate_target or len(target) != len(alternate_target):
        raise ValueError("distinct equal-length targets, key and wrong keys required")
    config = config or ProtocolConfig()
    tasks = [
        (marked, key, target, "marked-correct-key"),
        (unmarked, key, target, "unmarked-correct-key"),
        (alternate, key, target, "alternate-against-target"),
        (marked, key, alternate_target, "target-against-alternate"),
        (alternate, key, alternate_target, "alternate-correct-key"),
    ]
    for index in range(wrong_key_count):
        wrong = hashlib.sha256(b"hopID-S/disposable-wrong-key/" +
            str(seed).encode() + b"/" + str(index).encode() + b"/" + key).digest()
        if wrong == key:
            raise ValueError("derived key collision")
        tasks.extend([(marked, wrong, target, "marked-wrong-key"),
                      (unmarked, wrong, target, "unmarked-wrong-key")])
    order = np.random.default_rng(seed).permutation(len(tasks))
    committed = []
    for index in order:
        structure, reader_key, truth, control = tasks[index]
        # The reader receives no target, source, filename or control label.
        observed = read_payload(structure, reader_key, method, len(target), config)
        committed.append((truth, control, observed))
    return [Trial(protein, method, "clean", truth, observed, True, control)
            for truth, control, observed in committed]


def bit_dependence(trials: list[Trial]) -> list[dict]:
    """Pairwise empirical bit covariance among jointly decided observations.

    Supply a homogeneous group of one protein, method, challenge and control.
    """
    groups = {(t.protein, t.method, t.challenge, t.control, len(t.target)) for t in trials}
    if len(groups) > 1:
        raise ValueError("supply one homogeneous trial group")
    length = len(trials[0].target) if trials else 0
    result = []
    for i in range(length):
        for j in range(i + 1, length):
            pairs = [(t.observed[i], t.observed[j]) for t in trials
                     if t.written and len(t.observed) == length
                     and t.observed[i] is not None and t.observed[j] is not None]
            n = len(pairs)
            covariance = None
            if n:
                x, y = np.asarray(pairs, dtype=float).T
                covariance = float(np.mean((x-x.mean()) * (y-y.mean())))
            result.append(dict(first=i, second=j, jointly_decided=n, covariance=covariance))
    return result


def replay_archive(path, replay, expected_name: str = "aggregates.json") -> dict:
    """Verify an archive, extract to a fresh directory and compare replayed results.

    replay is a trusted local callable accepting the extraction directory. It
    returns JSON-compatible aggregates. No code from the ZIP is executed here.
    """
    from tempfile import TemporaryDirectory
    verified = verify_evidence_archive(path)
    if not _safe_name(expected_name):
        raise ValueError("unsafe expected aggregate name")
    with TemporaryDirectory(prefix="hopid-s-replay-") as directory:
        root = Path(directory)
        with zipfile.ZipFile(path) as archive:
            for name in archive.namelist():
                destination = root / name
                destination.parent.mkdir(parents=True, exist_ok=True)
                destination.write_bytes(archive.read(name))
        expected = json.loads((root / expected_name).read_text(encoding="utf-8"))
        actual = replay(root)
        # Normalize tuples and JSON scalar representations before comparison.
        actual = json.loads(json.dumps(actual, allow_nan=False, sort_keys=True))
        if actual != expected:
            raise ValueError("replayed aggregates differ from archive")
    return {**verified, "replay": "matched"}


def evaluate_challenge(protein: str, method: str, target: tuple[int, ...],
                       reference, challenged, key: bytes, challenge: str,
                       config=None, scoring_structure=None) -> tuple[Trial, dict]:
    """Read a challenged copy and diagnose assignment changes after committing the read.

    reference is the clean marked copy. scoring_structure may undo a known rigid
    transform for displacement scoring, and is never supplied to the reader.
    """
    from .structural_protocol import ProtocolConfig, channels, read_payload
    config = config or ProtocolConfig()
    try:
        observed = read_payload(challenged, key, method, len(target), config)
        status = "read"
    except (ValueError, KeyError) as exc:
        observed = (None,) * len(target)
        status = "unreadable: " + str(exc)
    trial = Trial(protein, method, challenge, target, observed, True)
    before = channels(reference, key, config.site_policy)[:len(target)]
    try:
        after = channels(challenged, key, config.site_policy)[:len(target)]
    except (ValueError, KeyError):
        after = ()
    original_keys = {a.key for a in reference.atoms}
    score_structure = challenged if scoring_structure is None else scoring_structure
    current_keys = {a.key for a in score_structure.atoms}
    try:
        geometry = displacement(reference, score_structure)
    except ValueError:
        geometry = {"rmsd": None, "max_displacement": None}
    diagnostics = dict(status=status,
        channel_reassignments=sum(a != b for a, b in zip(before, after)),
        channels_lost=max(0, len(before)-len(after)),
        missing_atoms=len(original_keys-current_keys),
        extra_atoms=len(current_keys-original_keys),
        parity_errors=sum(b is not None and b != t for b, t in zip(observed, target)),
        erasures=sum(b is None for b in observed), **geometry)
    return trial, diagnostics
