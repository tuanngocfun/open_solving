"""Release ledger consistency controls (not a replacement for arithmetic replay)."""
from copy import deepcopy
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("wave7_gate", ROOT / "verifiers/check_shards.py")
gate = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(gate)
MAN = ROOT / "certificates/noncube_occ_2401_manifest.json"
A, B = sorted((ROOT / "evidence").glob("r7_*_replay_2401_*.json"))

class GateTests(unittest.TestCase):
    def test_control(self):
        self.assertEqual(gate.merge(MAN, [B, A])["cases"], 28_800)

    def test_partial(self):
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            gate.merge(MAN, [A])

    def test_overlap(self):
        with self.assertRaisesRegex(ValueError, "Duplicate phase"):
            gate.merge(MAN, [A, B, A])

    def mut(self, callback, expected):
        report = deepcopy(gate.load(B))
        callback(report)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "mutated.json"
            path.write_text(json.dumps(report))
            with self.assertRaisesRegex(ValueError, expected):
                gate.merge(MAN, [A, path])

    def test_unpinned_data(self):
        self.mut(lambda r: r.update(check_deps_sha256=False), "Invalid evidence")

    def test_boundary_ledger(self):
        def mutation(r):
            r["global_worst"]["worst_num"] = gate.S2
            next(p for p in r["per_phase"] if p["idx"] == 299)["worst_num"] = gate.S2
        self.mut(mutation, "Invalid phase 299")

    def test_arithmetic_cross_check(self):
        self.mut(lambda r: r["brute_checks"][0].update(bf_val=0), "Bad brute reference")

if __name__ == "__main__":
    unittest.main()
