"""Small CLI regressions independent of external trajectories or plotting libraries."""

import csv
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

CORE = Path(
    os.environ.get(
        "REAX_CORE", Path(__file__).resolve().parents[1] / "bin/reax_tools_core"
    )
)
XYZ = '2\nLattice="20 0 0 0 20 0 0 0 20" Properties=species:S:1:pos:R:3\nH 2 2 2\nH 2 2 3\n'


def dump(z, tilt=False):
    box = "xy xz yz " if tilt else ""
    bounds = "0 21 1\n0 20 0\n0 20 0\n" if tilt else "0 20\n" * 3
    return (
        f"ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\nITEM: BOX BOUNDS {box}pp pp {z}\n"
        f"{bounds}ITEM: ATOMS id type x y z\n1 1 2 2 0.4\n2 1 2 2 19.6\n"
    )


class FrameContract(unittest.TestCase):
    def analyze(self, text, *args):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        source = root / ("input.lammpstrj" if text.startswith("ITEM:") else "input.xyz")
        source.write_text(text)
        result = subprocess.run(
            [CORE, "-t", "H", "-f", source, "-o", root, *args],
            check=True,
            text=True,
            capture_output=True,
            timeout=15,
        )
        return root, result.stderr, (root / "reax_tools.log").read_text()

    def test_boundary_faces(self):
        for tilt in (False, True):
            for z in ("ff", "ss", "mm", "sm", "mf", "fs", "pp"):
                with self.subTest(tilt=tilt, boundary=z):
                    root, err, _ = self.analyze(dump(z, tilt))
                    self.assertNotIn("unknown LAMMPS boundary", err)
                    with (root / "molecules.csv").open() as f:
                        self.assertEqual(
                            [r["formula"] for r in csv.DictReader(f)],
                            ["H2" if z == "pp" else "H"],
                        )

    def test_explicit_nonperiodic_cell(self):
        _, err, _ = self.analyze(
            XYZ.replace(" Properties=", ' pbc="F F F" Properties=')
        )
        self.assertFalse(err)
        _, err, _ = self.analyze("2\nno cell\nH 2 2 2\nH 2 2 3\n")
        self.assertIn("Warning: no cell information", err)

    def test_tail_warning_and_no_partial_reaction(self):
        for nt in ("1", "4"):
            for data in (XYZ, dump("pp")):
                for tail in (
                    data.rsplit("\n", 2)[0] + "\n",
                    data.split("ITEM: BOX")[0] if data != XYZ else "2\n",
                ):
                    with self.subTest(nt=nt, tail=tail):
                        root, err, log = self.analyze(
                            data + tail, "-nt", nt, "--dumpxyz", "1"
                        )
                        self.assertIn("Warning: skipping incomplete", err)
                        self.assertIn("frame 2 (expected 2 atoms", err)
                        self.assertIn("\nframes = 1\n", log)
                        self.assertIn("incomplete_frames_skipped = 1", log)
                        self.assertEqual(
                            len((root / "species_count.csv").read_text().splitlines()),
                            2,
                        )
                        self.assertEqual(
                            len(
                                (root / "reaction_events.csv").read_text().splitlines()
                            ),
                            1,
                        )
                        self.assertEqual(
                            len((root / "input.marked.xyz").read_text().splitlines()), 4
                        )

    def test_legacy_flags(self):
        for enabled in (True, False):
            args = [] if enabled else ["--no-track-reactions"]
            root, err, log = self.analyze(
                XYZ, "--stable-time", "3", "--no-reactions", *args
            )
            for option in ("--stable-time", "--no-reactions"):
                self.assertIn(f"{option} is obsolete", err)
            for name in (
                "reaction_events.csv",
                "reaction_event_pairs.csv",
                "transfer_flow.csv",
            ):
                self.assertEqual((root / name).exists(), enabled)
                self.assertEqual(name in log.splitlines(), enabled)

    def test_identical_species_exchange_updates_membership(self):
        header = '4\nLattice="20 0 0 0 20 0 0 0 20" Properties=species:S:1:pos:R:3\n'

        def frame(xs):
            return header + "".join(f"H {x} 1 1\n" for x in xs)

        # (12)(34) -> (13)(24) -> (13)(2)(4). Only the last dissociation counts.
        text = frame([1, 2, 8, 9]) + frame([1, 8, 2, 9]) + frame([1, 8, 2, 13])
        for nt in ("1", "4"):
            root, _, _ = self.analyze(text, "-nt", nt)
            with (root / "reaction_events.csv").open() as f:
                self.assertEqual(
                    [
                        (r["frame"], r["reactant_formulas"], r["product_formulas"])
                        for r in csv.DictReader(f)
                    ],
                    [("3", "H2", "H;H")],
                )

    def test_capacity_projection(self):
        # The middle edge is shortest, but choosing both outside edges scores higher.
        # In an equidistant chain, neither edge belongs to every optimum.
        for xs, want in [([1, 1.9, 2.5, 3.4], {(1, 2), (3, 4)}), ([2, 3, 4], set())]:
            rows = [f"H {x} 1 1 {i}\n" for i, x in enumerate(xs, 1)]
            header = f'{len(rows)}\nLattice="20 0 0 0 20 0 0 0 20" Properties=species:S:1:pos:R:3:id:I:1\n'
            frames = [rows, rows[::-1], rows[1:] + rows[:1]]
            for nt in ("1", "4"):
                root, err, _ = self.analyze(
                    "".join(header + "".join(r) for r in frames),
                    "-nt",
                    nt,
                    "--dump",
                    "1",
                )
                self.assertEqual(err, "")
                for i in range(1, 4):
                    text = (root / f"frame_{i}.data").read_text()
                    self.assertIn(f"\n{len(want)} bonds\n", text)
                    if want:
                        bonds = (
                            text.split("\nBonds\n\n")[1].split("\n\n")[0].splitlines()
                        )
                        self.assertEqual(
                            {tuple(sorted(map(int, row.split()[2:]))) for row in bonds},
                            want,
                        )
                self.assertEqual(
                    len((root / "reaction_events.csv").read_text().splitlines()), 1
                )

    def test_more_than_ten_neighbours(self):
        # Eight cube corners and six face centres on a sphere. Every H is
        # within Cu-H range, all H-H distances are outside their cutoff.
        from itertools import product

        points = list(product((-1.6, 1.6), repeat=3))
        for d in range(3):
            for sign in (-1, 1):
                points.append([sign * 2.8 if i == d else 0 for i in range(3)])
        rows = ["Cu 10 10 10\n"] + [f"H {10+x} {10+y} {10+z}\n" for x, y, z in points]
        for header in ('Lattice="30 0 0 0 30 0 0 0 30"', ""):
            for order in (rows, rows[::-1]):
                root, err, _ = self.analyze(
                    "15\n"
                    + header
                    + " Properties=species:S:1:pos:R:3\n"
                    + "".join(order),
                    "-tv",
                    "Cu:14",
                    "-tr",
                    "Cu:4.2",
                    "--no-rings",
                )
                with (root / "molecules.csv").open() as f:
                    self.assertEqual(
                        [r["formula"] for r in csv.DictReader(f)], ["H14Cu"]
                    )


if __name__ == "__main__":
    unittest.main()
