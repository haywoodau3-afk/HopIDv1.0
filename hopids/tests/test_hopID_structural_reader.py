import os
import subprocess
import sys

from markgray.hopID.structural_protocol import ProtocolConfig, read_payload
from markgray.hopID.structural_study import blind_batch_read
from markgray.hopID.structural_watermark import Atom, AtomKey, Structure


def test_restricted_batch_reader_matches_public_protocol():
    structure = Structure((
        Atom(AtomKey("A", 1, "CA"), "SER", "C", (0., 0., 0.), True),
        Atom(AtomKey("A", 1, "OG"), "SER", "O", (1., 1., 0.), True),
        Atom(AtomKey("A", 2, "CA"), "GLY", "C", (5., 0., 0.), True),
        Atom(AtomKey("A", 3, "CA"), "GLY", "C", (0., 6., 0.), True),
    ))
    config = ProtocolConfig(site_policy="backbone-clearance-v2")
    requests = [(b"a", "distance", 2, config), (b"b", "multihop", 2, config)]
    assert blind_batch_read(structure, requests) == [
        read_payload(structure, key, method, length, cfg) for key, method, length, cfg in requests
    ]


def test_reader_guard_denies_other_files_and_network(tmp_path):
    coordinate = tmp_path / "coordinates.cif"
    coordinate.write_text("allowed")
    forbidden = tmp_path / "other.txt"
    forbidden.write_text("hidden")
    program = """
import socket, sys
from markgray.hopID.structural_reader import restrict_reader
restrict_reader(sys.argv[1])
assert open(sys.argv[1]).read() == 'allowed'
for operation in (lambda: open(sys.argv[2]), lambda: socket.socket()):
    try:
        operation()
    except PermissionError:
        continue
    raise AssertionError('access was not blocked')
"""
    subprocess.run([sys.executable, "-c", program, str(coordinate), str(forbidden)],
                   env=dict(os.environ), check=True)
