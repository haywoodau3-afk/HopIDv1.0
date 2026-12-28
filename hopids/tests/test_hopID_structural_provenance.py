"""Reproducibility metadata for structural reports."""
import hashlib
import time

from markgray.hopID.structural_provenance import report_provenance, status_counts


def test_provenance_hashes_sources_code_and_lock(tmp_path):
    code = tmp_path / "src/markgray/hopID/structural_example.py"
    code.parent.mkdir(parents=True)
    code.write_text("value = 1\n")
    (tmp_path / "uv.lock").write_text("locked\n")
    (tmp_path / "pyproject.toml").write_text("[project]\n")
    (tmp_path / "source.cif").write_bytes(b"coordinates")
    report = report_provenance(tmp_path, {"example": "source.cif"}, time.monotonic(),
                               seeds={"noise": [1]}, outcomes={"written": 1})
    assert report["sources"]["example"]["sha256"] == hashlib.sha256(b"coordinates").hexdigest()
    assert report["structural_code_sha256"]["src/markgray/hopID/structural_example.py"] == (
        hashlib.sha256(code.read_bytes()).hexdigest())
    assert report["dependency_lock_sha256"] == hashlib.sha256(b"locked\n").hexdigest()
    assert report["elapsed_seconds"] >= 0
    assert report["peak_memory"]["scope"] == "process lifetime"
    assert report["seeds"] == {"noise": [1]}
    assert report["outcomes"] == {"written": 1}


def test_status_counts_include_failures_and_missing_status():
    assert status_counts(iter([{"status": "written"}, {"status": "unreachable"}, {}])) == {
        "missing": 1, "unreachable": 1, "written": 1}
