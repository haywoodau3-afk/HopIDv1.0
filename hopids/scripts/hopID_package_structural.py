"""Build the HopID-S evidence archive with audit scripts and focused tests."""
import argparse
from pathlib import Path
import tempfile
import zipfile

from markgray.hopID.structural_evaluation import write_evidence_archive
from markgray.hopID.structural_package import package
from markgray.hopID.structural_study import ROOT


def build(destination: Path) -> None:
    with tempfile.TemporaryDirectory(prefix="hopid-s-package-") as temp:
        base = Path(temp) / "base.zip"
        package(base)
        with zipfile.ZipFile(base) as archive:
            files = {name: archive.read(name) for name in archive.namelist() if name != "manifest.json"}
    for path in [ROOT / "scripts/hopID_audit_structural_release.py",
                 ROOT / "scripts/hopID_verify_structural_tables.py", Path(__file__).resolve(),
                 *(ROOT / "tests").glob("test_hopID_structural_*.py")]:
        files[path.relative_to(ROOT).as_posix()] = path.read_bytes()
    write_evidence_archive(destination, files)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    build(parser.parse_args().destination)
