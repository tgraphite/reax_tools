"""Exercise the published example, including the raw frame and network checks."""

import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "examples"))
from trace_n2o import analyze

CORE = Path(os.environ.get("REAX_CORE", ROOT / "bin/reax_tools_core"))


class Walkthrough(unittest.TestCase):
    def test_example(self):
        self.assertEqual(
            subprocess.check_output([CORE, "--version"], text=True).strip(),
            "ReaxTools " + (ROOT / "VERSION").read_text().strip(),
        )
        with tempfile.TemporaryDirectory() as tmp:
            for scale, events, entries, exits, unique, rapid, splits in [
                ("1.15", 1116, 110, 91, 47, 18, 17),
                ("1.20", 1191, 105, 92, 37, 27, 17),
                ("1.25", 1364, 115, 105, 36, 50, 5),
            ]:
                out = Path(tmp) / scale
                run = subprocess.run(
                    [
                        CORE,
                        "-f",
                        ROOT / "test/energetic.xyz",
                        "-o",
                        out,
                        "-r",
                        scale,
                        "--dump",
                        "1",
                        "--dumpxyz",
                        "1",
                        "-nt",
                        "4",
                    ],
                    capture_output=True,
                    check=True,
                    text=True,
                )
                self.assertFalse(run.stderr)
                result = analyze(out)
                self.assertEqual(len(result["series"]), 40)
                self.assertEqual(
                    [
                        result[k]
                        for k in ["events", "entries", "exits", "unique", "rapid"]
                    ],
                    [events, entries, exits, unique, rapid],
                )
                self.assertEqual(result["pairs"], unique)
                self.assertEqual(result["retained"], unique)
                self.assertEqual(len(result["split_ids"]), splits)
                self.assertEqual(sum(result["splits"].values()), splits)
                if scale != "1.20":
                    continue
                for frame, expected in {
                    1: [149, 121, 95, 12, 0, 0, 1],
                    2: [88, 32, 158, 51, 13, 10, 10],
                    10: [49, 6, 157, 62, 47, 20, 28],
                    20: [28, 5, 153, 67, 55, 21, 35],
                    40: [13, 3, 148, 69, 55, 13, 41],
                }.items():
                    formulas = ["N3O4", "H4N", "H3N", "H2O", "NO2", "N2O", "N2"]
                    self.assertEqual(
                        [result["inventory"][frame][k] for k in formulas], expected
                    )
                with (out / "bond_count.csv").open() as f:
                    bonds = list(csv.DictReader(f))
                self.assertEqual(
                    [(r["N-H"], r["O-H"]) for r in bonds[:2]],
                    [("769", "95"), ("672", "192")],
                )
                self.assertEqual(result["splits"], {"N-N": 5, "N-O": 12})
                self.assertEqual(
                    result["contacts"],
                    [(8, 2.053, False), (9, 1.940, True), (10, 2.516, False)],
                )
                self.assertEqual(
                    (result["associations"], result["separations"]), (41, 41)
                )
                self.assertIn(
                    (9, [645, 839, 883], [648, 830, 834, 947], [(830, 839)]),
                    result["examples"],
                )
                with (out / "reaction_event_pairs.csv").open() as f:
                    witness = [
                        (r["frame"], r["target_formula"], r["atom_overlap"])
                        for r in csv.DictReader(f)
                        if r["event_id"] == "277"
                    ]
                self.assertEqual(
                    sorted(witness), [("9", "HNO2", "4"), ("9", "N2O", "3")]
                )
                for script, args in [
                    (
                        "check_reax_outputs.py",
                        ["--expect-events", "1191", "--expect-transfer-edges", "692"],
                    ),
                    (
                        "audit_event_network_consistency.py",
                        ["--expect-event-pairs", "3350"],
                    ),
                ]:
                    subprocess.run(
                        [sys.executable, ROOT / "test" / script, out, *args], check=True
                    )
                # Thread scheduling may not change the scientific tables.
                single = Path(tmp) / "serial"
                subprocess.run(
                    [CORE, "-f", ROOT / "test/energetic.xyz", "-o", single, "-nt", "1"],
                    check=True,
                    stdout=subprocess.DEVNULL,
                )
                self.assertEqual(len(list(out.glob("*.csv"))), 8)
                for f in out.glob("*.csv"):
                    self.assertEqual(
                        f.read_bytes(), (single / f.name).read_bytes(), f.name
                    )


if __name__ == "__main__":
    unittest.main()
