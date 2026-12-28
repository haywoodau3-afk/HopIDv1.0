"""Recompute saved control summaries and matched benchmark contrasts."""
import argparse
import json
from pathlib import Path

from markgray.hopID.structural_controls_run import summarize
from markgray.hopID.structural_evaluation import matched_contrast


def verify(root: Path) -> dict:
    controls = [root / "development-v2/controls-challenges.json", root / "validation/controls.json"]
    benchmarks = [root / "benchmark-final.json", root / "validation/benchmark.json"]
    control_rows = contrast_rows = 0
    for path in controls:
        data = json.loads(path.read_text())
        for row in data["rows"]:
            exact = row["status"] == "read" and row["observed"] == row["target"]
            if exact != row["exact"]:
                raise ValueError(f"incorrect control outcome: {path}")
        if summarize(data["rows"]) != data["summaries"]:
            raise ValueError(f"control summary mismatch: {path}")
        control_rows += len(data["rows"])
    for path in benchmarks:
        data = json.loads(path.read_text())
        for protein in data.get("proteins", data).values():
            settings = protein["settings"]
            for contrast in protein["contrasts"]:
                baseline = contrast["contrast"].removeprefix("multihop-minus-")
                group = [r for r in protein["trials"] if all(r[k] == contrast[k]
                         for k in ("beta", "step", "budget", "sigma"))]
                def select(method):
                    return [{"pair": r["seed"], "rmsd": r["rmsd"] if r["written"] else None,
                             "max_displacement": r["max_displacement"], "exact": r["exact"]}
                            for r in group if r["method"] == method]
                computed = matched_contrast(select("multihop"), select(baseline),
                    settings["rmsd_tolerance"], settings["maximum_tolerance"])
                if json.loads(json.dumps(computed)) != {k: contrast[k] for k in computed}:
                    raise ValueError(f"contrast mismatch: {path}")
                contrast_rows += 1
    return {"control_rows": control_rows, "contrast_rows": contrast_rows, "status": "matched"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report_directory", type=Path)
    print(json.dumps(verify(parser.parse_args().report_directory), indent=2))
