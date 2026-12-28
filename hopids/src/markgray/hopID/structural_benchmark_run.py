"""Run the predeclared paired benchmark on the development panel."""
from dataclasses import asdict
import argparse
import json
from pathlib import Path
import time

from .structural_benchmark import BenchmarkSettings, run_benchmark, select_primary
from .structural_protocol import byte_bits, channels
from .structural_study import KEY, PANEL, ROOT
from .structural_provenance import report_provenance, status_counts
from .structural_watermark import enumerate_variants, load_structure, protected_residues


def run_panel_benchmark(panel: dict[str, str], settings: BenchmarkSettings) -> dict:
    started = time.monotonic()
    reports = {}
    for name, relative in panel.items():
        original = load_structure(ROOT / relative)
        protected = protected_residues(original)
        selected = {c.mobile.residue_key for c in channels(original, KEY, settings.site_policy)[:8]}
        residues = {a.key.residue_key for a in original.atoms if a.polymer}
        candidates = tuple(enumerate_variants(original, protected | (residues - selected)))
        reports[name] = run_benchmark(original, KEY, candidates, protected, byte_bits(b"H"), settings)
        print(f"Completed benchmark for {name}", flush=True)
    selection = select_primary(reports, sigma=.03, budget=.15)
    provenance = report_provenance(ROOT, panel, started,
        seeds={"noise": list(settings.seeds), "repacking": settings.seeds[0]},
        outcomes={
            "write_status": status_counts(row for report in reports.values()
                                          for row in report["writes"]),
            "trial_status": status_counts(row for report in reports.values()
                                          for row in report["trials"]),
            "repacking_status": status_counts(row for report in reports.values()
                                              for row in report["repacking"]),
        })
    return {"settings": asdict(settings), "proteins": reports,
            "selection": selection, "provenance": provenance}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--repack", action="store_true",
                        help="Include the costly greedy chi1 clash-only repacking proxy")
    parser.add_argument("--steps", type=float, nargs="+", default=(.08, .12))
    parser.add_argument("--betas", type=float, nargs="+", default=(.8, 1.1, 1.4))
    parser.add_argument("--site-policy", choices=("keyed-v1", "backbone-clearance-v2"),
                        default="keyed-v1")
    args = parser.parse_args()
    settings = BenchmarkSettings(betas=tuple(args.betas), steps=tuple(args.steps),
                                 repack=args.repack, site_policy=args.site_policy)
    result = run_panel_benchmark(PANEL, settings)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)


if __name__ == "__main__":
    main()
