"""Paired benchmark contracts on synthetic coordinates."""
import pytest

from markgray.hopID.structural_benchmark import BenchmarkSettings, run_benchmark
from markgray.hopID.structural_watermark import Atom, AtomKey, Structure


def fixture():
    return Structure((
        Atom(AtomKey("A", 1, "CA"), "SER", "C", (0., 0., 0.), True),
        Atom(AtomKey("A", 1, "OG"), "SER", "O", (1., 1., 0.), True),
        Atom(AtomKey("A", 2, "CA"), "GLY", "C", (5., 0., 0.), True),
        Atom(AtomKey("A", 3, "CA"), "GLY", "C", (0., 6., 0.), True),
    ))


def test_sweep_keeps_failed_attempts_and_pairs_identical_noise_seeds():
    original = fixture()
    settings = BenchmarkSettings(betas=(1.1,), steps=(.12,), rmsd_budgets=(.05,),
        sigmas=(0., .1), seeds=(2, 3), repack=False)
    result = run_benchmark(original, b"test", [original], set(), (1,), settings)
    assert len(result["writes"]) == 3
    assert len(result["trials"]) == 9
    assert len(result["contrasts"]) == 4
    assert {r["method"] for r in result["writes"]} == {"distance", "edge-summary", "multihop"}
    assert all(r["status"] for r in result["trials"])
    assert all(r["left_attempts"] == r["right_attempts"] for r in result["contrasts"])


def test_invalid_sweep_is_rejected():
    with pytest.raises(ValueError):
        BenchmarkSettings(steps=(0.,))


def test_prepared_writer_agrees_with_public_writer_for_noop():
    from markgray.hopID.structural_benchmark import prepare_candidates, benchmark_write
    from markgray.hopID.structural_protocol import ProtocolConfig, encode_payload, read_payload
    original = fixture()
    config = ProtocolConfig(distance_step=.123, path_step=.123, minimum_margin=0)
    options, rejected = prepare_candidates(original, [original], set())
    assert rejected == 0
    for method in ("distance", "edge-summary", "multihop"):
        bit = read_payload(original, b"test", method, 1, config)[0]
        if bit is None:
            continue
        marked, info = benchmark_write(original, b"test", method, (bit,), options, set(), config)
        standard = encode_payload(original, b"test", method, (bit,), [original], config)
        assert info["status"] == "written"
        assert marked == standard.structure == original


def test_primary_selection_counts_failed_attempts():
    from markgray.hopID.structural_benchmark import select_primary
    rows = [{"method": "multihop", "sigma": .03, "budget": .15, "beta": 1.1,
             "step": step, "exact": exact, "written": exact,
             "rmsd": .01 if exact else None}
            for step, exact in ((.12, False), (.08, True))]
    selected = select_primary({"synthetic": {"trials": rows}}, sigma=.03, budget=.15)
    assert selected["selected"]["step"] == .08
    assert selected["scores"][1]["mean_exact"] == 0
