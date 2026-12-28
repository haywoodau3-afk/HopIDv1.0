"""Behavior checks for the public E8 evidence reconciliation seam."""
from __future__ import annotations

import copy
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from reconcile import reconcile_e8  # noqa: E402


class ReconcileE8Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.evidence = ROOT / "evidence"
        cls.results = json.loads((cls.evidence / "e8-results.json").read_text())
        cls.protocol = json.loads((cls.evidence / "frozen-protocol.json").read_text())
        cls.host = (cls.evidence / "1hrc.pdb").read_bytes()

    def test_reconciles_full_frozen_case_and_control_counts(self):
        audit = reconcile_e8(self.results, self.protocol, self.host)
        self.assertEqual(audit["case_count"], 18)
        self.assertEqual(audit["clean_exact_recoveries"], 18)
        self.assertEqual(audit["tamper_controls"], {"attempts": 12, "rejections": 12})
        self.assertEqual(audit["uncorrected_erasure_controls"], {"attempts": 12, "failures": 12})
        self.assertEqual(audit["hamming_erasure_controls"], {
            "cases": 6, "exact_recoveries": 6, "erased_sidecars": 1000
        })

    def test_archived_replay_inputs_and_code_match_recorded_provenance(self):
        provenance = self.results["provenance"]
        replay = ROOT / "replay"
        paths = {
            "host_sha256": ROOT / "evidence/1hrc.pdb",
            "protocol_sha256": replay / "experiments/hopID/ticket-37/frozen-protocol.json",
            "runner_sha256": replay / "experiments/hopID/ticket-37/run_e8.py",
            "structure_adapter_sha256": replay / "src/markgray/hopID/structure.py",
            "codec_sha256": replay / "src/markgray/hopID/ticket37.py",
            "watermark_sha256": replay / "src/markgray/hopID/watermark.py",
        }
        for field, path in paths.items():
            with self.subTest(field=field):
                import hashlib
                self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), provenance[field])
        self.assertTrue((replay / "run_e8_replay.py").is_file())
        self.assertFalse((replay / "experiments/hopID/ticket-37/inputs/1hrc.pdb").exists())

    def test_reports_complete_meaningful_aes_gcm_wire_cost(self):
        audit = reconcile_e8(self.results, self.protocol, self.host)
        self.assertEqual(audit["meaningful_aes_gcm_no_compression"], {
            "payload_bytes": 13,
            "gross_bits": 424,
            "sidecar_count": 424,
            "sidecar_bytes": 1_384_838,
            "envelope_bytes": 880,
            "companion_wire_bytes": 1_385_718,
            "host_pdb_bytes": 111_213,
            "paired_package_bytes_if_host_is_sent": 1_496_931,
        })

    def test_companion_removal_leaves_no_payload_bits_to_recover(self):
        audit = reconcile_e8(self.results, self.protocol, self.host)
        self.assertEqual(audit["companion_removal"], {
            "required_sidecars": 424,
            "available_sidecars_after_removal": 0,
            "recoverable_bits_after_removal": 0,
            "exact_message_recovery": False,
        })

    def test_rejects_a_transmitted_cost_that_does_not_equal_its_parts(self):
        altered = copy.deepcopy(self.results)
        altered["case_results"]["meaningful/aes_gcm/compress=false"]["transmitted_bytes"] -= 1
        with self.assertRaisesRegex(ValueError, "wire-byte ledger mismatch"):
            reconcile_e8(altered, self.protocol, self.host)

    def test_rejects_host_bytes_that_do_not_match_frozen_protocol(self):
        with self.assertRaisesRegex(ValueError, "host checksum differs"):
            reconcile_e8(self.results, self.protocol, self.host + b" ")


if __name__ == "__main__":
    unittest.main()
