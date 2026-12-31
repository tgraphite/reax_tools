"""Exercise the published example, including the raw frame and network checks."""

import csv
import io
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "examples"))
from compare_runs import parse_channel, reactions
from plot_overview import stages
from trace_n2o import analyze

CORE = Path(os.environ.get("REAX_CORE", ROOT / "bin/reax_tools_core"))


class Walkthrough(unittest.TestCase):
    def test_compare_runs(self):
        with tempfile.TemporaryDirectory() as tmp:
            runs = [Path(tmp) / scale for scale in ("1.15", "1.20", "1.25")]
            for root in runs:
                result = subprocess.run(
                    [
                        CORE,
                        "-f",
                        ROOT / "test/energetic.xyz",
                        "-o",
                        root,
                        "-r",
                        root.name,
                    ],
                    check=True,
                    capture_output=True,
                    text=True,
                )
                self.assertFalse(result.stderr)
                self.assertIn("40 frames", result.stdout)
                self.assertIn("reaction events", result.stdout)
                for hidden in (
                    "Atom Types",
                    "Bond radius",
                    "atom-overlap",
                    "raw ",
                    "Frame ",
                ):
                    self.assertNotIn(hidden, result.stdout)

            def compare(roots, *args):
                result = subprocess.run(
                    [sys.executable, ROOT / "examples/compare_runs.py", *roots, *args],
                    check=True,
                    capture_output=True,
                    text=True,
                )
                self.assertFalse(result.stderr)
                return list(csv.DictReader(io.StringIO(result.stdout)))

            table = compare(runs, "--tail", "13")
            self.assertEqual([r["run"] for r in table], list(map(str, runs)))
            for row, expected in zip(
                table,
                [
                    (46.92, 1116, 9, 9, 424),
                    (40.31, 1191, 67, 66, 420),
                    (36.85, 1364, 121, 117, 408),
                ],
            ):
                self.assertEqual(round(float(row["H2O_last13_mean"]), 2), 70.31)
                self.assertEqual(
                    (row["N-H_change"], row["O-H_change"]), ("-159", "159")
                )
                self.assertEqual(
                    (
                        round(float(row["N2_last13_mean"]), 2),
                        int(row["events"]),
                        int(row["H3N+N3O3->H3N4O3"]),
                        int(row["H3N4O3->H3N+N3O3"]),
                        int(row["H4N->H3N_net_atoms"]),
                    ),
                    expected,
                )

            base = runs[1]
            self.assertEqual(stages(base), ([446, 394, 351], [58, 11, 1], [6, 3, 4]))
            changed = [0, 0, 0]
            channel = "H4N+H4N+N3O4=H3N+H3N+H2O+N3O3"
            late = parse_channel("N3O3+H3N=H3N4O3")
            late_counts = [0, 0]
            for frame, left, right in reactions(base):
                stage = (frame - 2) // 13
                changed[stage] += left.count("H2O") != right.count("H2O")
                if (left, right) == parse_channel(channel):
                    self.assertEqual(stage, 0)
                if stage == 2:
                    late_counts[0] += (left, right) == late
                    late_counts[1] += (left, right) == late[::-1]
            self.assertEqual(changed, [60, 13, 5])
            self.assertEqual(late_counts, [18, 16])
            (row,) = compare(
                [base],
                "--species",
                "H2O,N2",
                "--bonds",
                "O-H",
                "--channel",
                channel,
                "--edge",
                "H4N,H2O",
            )
            self.assertEqual(row["H4N+H4N+N3O4->H2O+H3N+H3N+N3O3"], "8")
            self.assertEqual(row["H4N->H2O_net_atoms"], "61")
            self.assertNotIn("N-H_change", row)
            self.assertNotIn("H3N_start", row)
            log = (base / "reax_tools.log").read_text()
            self.assertIn("event_pairs = 3350", log)
            self.assertIn("cutoff_1_3 = 1.950000", log)

            for extra in [
                ("--tail", "41"),
                ("--bonds", "missing"),
                ("--channel", "H2O=H2O"),
            ]:
                result = subprocess.run(
                    [sys.executable, ROOT / "examples/compare_runs.py", base, *extra],
                    text=True,
                    capture_output=True,
                )
                self.assertEqual(result.returncode, 2)
                self.assertEqual(result.stdout, "")

            # A rerun with tracking disabled can leave stale tables in an existing directory.
            subprocess.run(
                [
                    CORE,
                    "-f",
                    ROOT / "test/energetic.xyz",
                    "-o",
                    base,
                    "--no-track-reactions",
                ],
                check=True,
                capture_output=True,
            )
            result = subprocess.run(
                [sys.executable, ROOT / "examples/compare_runs.py", runs[0], base],
                text=True,
                capture_output=True,
            )
            self.assertIn("needs reaction tracking", result.stderr)
            self.assertEqual(result.stdout, "")

    def test_atom_and_network_regressions(self):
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
