"""Blind HopID-S reader. Accepts a coordinate file and public protocol parameters."""
from __future__ import annotations

import argparse
import json
import os
import sys

from .structural_protocol import ProtocolConfig, read_payload
from .structural_watermark import load_structure


def restrict_reader(coordinates: str) -> None:
    """Limit trusted Python reader I/O to the supplied file.

    This is an audit-hook guard for accidental access, not an OS security
    boundary against hostile native code.
    """
    allowed = os.path.realpath(coordinates)

    def audit(event, args):
        if event == "open":
            path, mode, flags = args
            if (not isinstance(path, (str, bytes)) or os.path.realpath(path) != allowed
                    or flags & (os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_TRUNC)):
                raise PermissionError("reader may only open its coordinate input")
        if event.startswith(("socket.", "subprocess.", "os.system", "os.exec",
                             "os.spawn", "os.listdir", "os.scandir", "os.chdir")):
            raise PermissionError("reader cannot access external resources")

    sys.addaudithook(audit)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coordinates")
    parser.add_argument("--key-hex")
    parser.add_argument("--method", choices=("distance", "single-hop", "multihop", "edge-summary"))
    parser.add_argument("--bits", type=int)
    parser.add_argument("--batch", action="store_true", help="Read public requests from stdin")
    parser.add_argument("--beta", type=float, default=1.1)
    parser.add_argument("--distance-step", type=float, default=.12)
    parser.add_argument("--path-step", type=float, default=.12)
    parser.add_argument("--minimum-margin", type=float, default=.05)
    parser.add_argument("--site-policy", choices=("keyed-v1", "backbone-clearance-v2"),
                        default="keyed-v1")
    args = parser.parse_args()
    if args.batch:
        requests = json.load(sys.stdin)
    elif args.key_hex and args.method and args.bits:
        requests = [{"key_hex": args.key_hex, "method": args.method, "bits": args.bits,
                     "config": {"beta": args.beta, "distance_step": args.distance_step,
                                "path_step": args.path_step, "minimum_margin": args.minimum_margin,
                                "site_policy": args.site_policy}}]
    else:
        parser.error("provide a key, method and bit count or use --batch")
    restrict_reader(args.coordinates)
    structure = load_structure(args.coordinates)
    results = [read_payload(structure, bytes.fromhex(r["key_hex"]), r["method"], r["bits"],
                            ProtocolConfig(**r["config"])) for r in requests]
    print(json.dumps(results if args.batch else results[0]))


if __name__ == "__main__":
    main()
