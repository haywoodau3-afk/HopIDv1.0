"""HopID-S virtual geometry descriptors and blind, keyed structural QIM."""
from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, replace
import hmac
import math
from scipy.spatial import cKDTree

from .structural_watermark import AtomKey, Structure, validate_variant


@dataclass(frozen=True)
class ProtocolConfig:
    beta: float = 1.1
    distance_step: float = 0.12
    path_step: float = 0.12
    minimum_margin: float = 0.05
    site_policy: str = "keyed-v1"

    def __post_init__(self):
        if any(not math.isfinite(v) or v <= 0 for v in
               (self.beta, self.distance_step, self.path_step)):
            raise ValueError("beta and quantization steps must be finite and positive")
        if not 0 <= self.minimum_margin < 0.5:
            raise ValueError("minimum_margin must lie in [0, 0.5)")
        if self.site_policy not in ("keyed-v1", "backbone-clearance-v2"):
            raise ValueError("unknown site policy")


@dataclass(frozen=True)
class Quantized:
    bit: int | None
    index: int
    margin: float


def quantize(value: float, step: float, minimum_margin: float = 0.05) -> Quantized:
    """Nearest zero-origin grid index, erasing ties and near-boundary values.

    Margin is measured in units of the grid step.
    """
    if not math.isfinite(value) or not math.isfinite(step) or step <= 0:
        raise ValueError("finite value and positive step required")
    if not 0 <= minimum_margin < 0.5:
        raise ValueError("invalid margin")
    scaled = value / step
    index = math.floor(scaled + 0.5)
    margin = max(0.0, 0.5 - abs(scaled - index))
    bit = None if margin <= minimum_margin + 1e-12 else index % 2
    return Quantized(bit, index, margin)


def distance_descriptor(distance: float, config: ProtocolConfig = ProtocolConfig()) -> float:
    """Log rate relative to k0 with R0 = 0 Å."""
    if not math.isfinite(distance) or distance < 0:
        raise ValueError("distance must be finite and nonnegative")
    return -config.beta * distance


def hopping_descriptor(route1: Sequence[float], route2: Sequence[float],
                       config: ProtocolConfig = ProtocolConfig()) -> float:
    """Log ratio of isolated irreversible two-hop mean passage times."""
    def log_time(route: Sequence[float]) -> float:
        if len(route) != 2 or any(not math.isfinite(r) or r < 0 for r in route):
            raise ValueError("a route needs two finite nonnegative distances")
        a, b = (config.beta * r for r in route)
        high, low = max(a, b), min(a, b)
        return high + math.log1p(math.exp(low - high))
    return log_time(route2) - log_time(route1)


@dataclass(frozen=True)
class Channel:
    mobile: AtomKey
    donor: AtomKey
    acceptor: AtomKey
    fixed_relay: AtomKey


@dataclass(frozen=True)
class PathMeasurements:
    mobile_route: tuple[float, float]
    fixed_route: tuple[float, float]
    endpoint_distance: float
    selectivity: float


@dataclass(frozen=True)
class SlotResult:
    channel: Channel | None
    target: int
    value: float | None
    margin: float | None
    displacement_squared: float | None
    reason: str


@dataclass(frozen=True)
class WriteResult:
    structure: Structure | None
    slots: tuple[SlotResult, ...]
    reason: str


def _key_order(key: AtomKey) -> tuple:
    return key.chain, key.seq, key.insertion, key.name


def _residue(key: AtomKey) -> tuple[str, int, str]:
    return key.chain, key.seq, key.insertion


def channels(structure: Structure, key: bytes, site_policy: str = "keyed-v1") -> tuple[Channel, ...]:
    """Order channels using identities and fixed C-alpha geometry only."""
    if not isinstance(key, bytes) or not key:
        raise ValueError("a nonempty key is required")
    if site_policy not in ("keyed-v1", "backbone-clearance-v2"):
        raise ValueError("unknown site policy")
    atoms = {a.key: a for a in structure.atoms}
    if len(atoms) != len(structure.atoms):
        raise ValueError("duplicate atom identities")
    alpha = sorted((a for a in atoms.values() if a.polymer and a.key.name == "CA"),
                   key=lambda a: _key_order(a.key))
    if len(alpha) < 3:
        return ()
    tree = cKDTree([a.xyz for a in alpha])
    distances, _ = tree.query([a.xyz for a in alpha], k=3)
    mobile_names = {"SER": "OG", "THR": "OG1", "VAL": "CG1",
                    "LEU": "CG", "ILE": "CG1"}
    result = []
    for i, anchor in enumerate(alpha):
        residue_key = _residue(anchor.key)
        name = mobile_names.get(anchor.residue)
        if name is None:
            continue
        mobile = AtomKey(anchor.key.chain, anchor.key.seq, name, anchor.key.insertion)
        # Include all ties at the rounded second-neighbour distance.
        neighbors = tree.query_ball_point(anchor.xyz, float(distances[i, 2]) + 1e-6)
        others = [alpha[j] for j in neighbors if _residue(alpha[j].key) != residue_key]
        others.sort(key=lambda a: (round(math.dist(a.xyz, anchor.xyz), 6), _key_order(a.key)))
        if len(others) < 2:
            continue
        donor, acceptor = others[:2]
        if min(math.dist(donor.xyz, anchor.xyz), math.dist(acceptor.xyz, anchor.xyz)) < 2:
            continue
        result.append(Channel(mobile, donor.key, acceptor.key, anchor.key))

    # The second policy uses fixed alpha-carbon geometry and nonpolymer atoms
    # to avoid crowded sites and sites near cofactors. It never reads chi1.
    clearance = {}
    if site_policy == "backbone-clearance-v2":
        ca_tree = cKDTree([a.xyz for a in alpha]) if alpha else None
        ligands = [a.xyz for a in atoms.values() if not a.polymer
                   and a.residue not in ("HOH", "WAT", "DOD")]
        ligand_tree = cKDTree(ligands) if ligands else None
        for a in alpha:
            crowding = len(ca_tree.query_ball_point(a.xyz, 8.0)) if ca_tree else 0
            near_ligand = ligand_tree is not None and ligand_tree.query(a.xyz)[0] <= 8.0
            clearance[a.key.residue_key] = (near_ligand, crowding)
        result = [c for c in result if not clearance[c.mobile.residue_key][0]]

    def rank(channel: Channel):
        identity = repr(_key_order(channel.mobile)).encode("utf-8")
        keyed = hmac.digest(key, b"hopID-S/channel/v1/" + identity, "sha256")
        return (clearance.get(channel.mobile.residue_key, (False, 0)), keyed,
                _key_order(channel.mobile))
    return tuple(sorted(result, key=rank))


def channel_value(structure: Structure, channel: Channel, method: str,
                  config: ProtocolConfig = ProtocolConfig()) -> float:
    points = {a.key: a.xyz for a in structure.atoms}
    m, d, a, r = (points[k] for k in (channel.mobile, channel.donor,
                                     channel.acceptor, channel.fixed_relay))
    if method in ("distance", "single-hop"):
        return distance_descriptor(math.dist(m, d), config)
    if method == "multihop":
        return hopping_descriptor((math.dist(d, m), math.dist(m, a)),
                                  (math.dist(d, r), math.dist(r, a)), config)
    if method == "edge-summary":
        return config.beta * (math.dist(d, r) + math.dist(r, a)
                              - math.dist(d, m) - math.dist(m, a))
    raise ValueError("unknown method")


def path_measurements(structure: Structure, channel: Channel,
                      config: ProtocolConfig = ProtocolConfig()) -> PathMeasurements:
    """Return the four edge lengths and fixed endpoint separation in Å."""
    points = {a.key: a.xyz for a in structure.atoms}
    m, d, a, r = (points[k] for k in (channel.mobile, channel.donor,
                                     channel.acceptor, channel.fixed_relay))
    first = (math.dist(d, m), math.dist(m, a))
    second = (math.dist(d, r), math.dist(r, a))
    return PathMeasurements(first, second, math.dist(d, a),
                            hopping_descriptor(first, second, config))


def _quantized(structure: Structure, channel: Channel, method: str,
               config: ProtocolConfig) -> tuple[float, Quantized]:
    value = channel_value(structure, channel, method, config)
    step = config.path_step if method in ("multihop", "edge-summary") else config.distance_step
    return value, quantize(value, step, config.minimum_margin)


def read_payload(structure: Structure, key: bytes, method: str, bit_count: int,
                 config: ProtocolConfig = ProtocolConfig()) -> tuple[int | None, ...]:
    """Read using coordinates, chemical identities, key and public rules alone."""
    if bit_count < 1:
        raise ValueError("bit_count must be positive")
    if method not in ("distance", "single-hop", "multihop", "edge-summary"):
        raise ValueError("unknown method")
    selected = channels(structure, key, config.site_policy)[:bit_count]
    bits = []
    for channel in selected:
        try:
            bits.append(_quantized(structure, channel, method, config)[1].bit)
        except KeyError:
            bits.append(None)
    return tuple(bits + [None] * (bit_count - len(bits)))


def byte_bits(payload: bytes) -> tuple[int, ...]:
    """Return most-significant-bit first."""
    return tuple((value >> shift) & 1 for value in payload for shift in range(7, -1, -1))


def encode_payload(structure: Structure, key: bytes, method: str, bits: Sequence[int],
                   candidates: Iterable[Structure], config: ProtocolConfig = ProtocolConfig(),
                   protected: frozenset = frozenset()) -> WriteResult:
    """Choose minimum displacement for fixed slots and validate the combined copy.

    Candidates must be single-residue variants of the original. The reader
    receives neither this collection nor the selected sites.
    """
    if method not in ("distance", "single-hop", "multihop", "edge-summary"):
        raise ValueError("unknown method")
    if not bits or any(type(b) is not int or b not in (0, 1) for b in bits):
        raise ValueError("bits must be a nonempty sequence of integers 0 or 1")
    selected = channels(structure, key, config.site_policy)[:len(bits)]
    if len(selected) < len(bits):
        return WriteResult(None, (), "insufficient_channels")
    original = {a.key: a for a in structure.atoms}
    wanted = {_residue(c.mobile) for c in selected}
    options: dict[tuple, list[tuple[float, Structure]]] = {}
    for variant in candidates:
        if len(variant.atoms) != len(original) or {a.key for a in variant.atoms} != set(original):
            continue
        changed = [a for a in variant.atoms if a.xyz != original[a.key].xyz]
        if not changed:
            continue
        residues = {_residue(a.key) for a in changed}
        if len(residues) != 1:
            continue
        residue = next(iter(residues))
        if residue not in wanted or residue in protected:
            continue
        if not validate_variant(structure, variant, protected)["accepted"]:
            continue
        cost = sum(math.dist(a.xyz, original[a.key].xyz) ** 2 for a in changed)
        options.setdefault(residue, []).append((cost, variant))
    chosen = dict(original)
    slots = []
    for channel, bit in zip(selected, bits):
        if channel.mobile not in original:
            slots.append(SlotResult(channel, bit, None, None, None, "missing_atom"))
            continue
        choices = [(0.0, structure)] + options.get(_residue(channel.mobile), [])
        valid = []
        for cost, candidate in choices:
            value, q = _quantized(candidate, channel, method, config)
            if q.bit == bit:
                valid.append((cost, value, q.margin, candidate))
        if not valid:
            slots.append(SlotResult(channel, bit, None, None, None, "unreachable"))
            continue
        cost, value, margin, candidate = min(valid, key=lambda v: (v[0], -v[2], v[1]))
        for atom in candidate.atoms:
            if _residue(atom.key) == _residue(channel.mobile):
                chosen[atom.key] = atom
        slots.append(SlotResult(channel, bit, value, margin, cost, "written"))
    if any(s.reason != "written" for s in slots):
        return WriteResult(None, tuple(slots), "unreachable")
    marked = replace(structure, atoms=tuple(chosen[a.key] for a in structure.atoms))
    if not validate_variant(structure, marked, protected)["accepted"]:
        return WriteResult(None, tuple(slots), "joint_geometry_rejected")
    if read_payload(marked, key, method, len(bits), config) != tuple(bits):
        return WriteResult(None, tuple(slots), "joint_read_mismatch")
    return WriteResult(marked, tuple(slots), "written")
