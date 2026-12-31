"""Check the optional Python readers against real core outputs."""

import importlib.util
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
CORE = Path(os.environ.get("REAX_CORE", ROOT / "bin/reax_tools_core"))
sys.path.insert(0, str(ROOT / "src/python"))


@unittest.skipUnless(
    all(importlib.util.find_spec(name) for name in ("pandas", "networkx")),
    "Python plotting dependencies unavailable",
)
class VizContract(unittest.TestCase):
    def test_network_and_disabled_tables(self):
        from reax_tools_viz.io import load_bundle, read_transfer_flow
        from reax_tools_viz.filters import filter_transfer_flow

        with tempfile.TemporaryDirectory() as tmp:

            def analyze(folder, *args):
                path = Path(tmp) / folder
                subprocess.run(
                    [CORE, "-f", ROOT / "test/energetic.xyz", "-o", path, *args],
                    check=True,
                    stdout=subprocess.DEVNULL,
                )
                return load_bundle(path)

            bundle = analyze("normal")
            flow = read_transfer_flow(bundle)

            def amounts(df, a, b):
                hits = df[(df.source_formula == a) & (df.target_formula == b)]
                return int(hits["count"].sum()), int(hits["atom_transfer"].sum())

            self.assertEqual(amounts(flow, "N2O", "H3N3O"), (42, 126))
            self.assertEqual(amounts(flow, "H4N", "H3N"), (125, 500))
            self.assertEqual(amounts(flow, "H3N", "H4N"), (20, 80))
            net = filter_transfer_flow(flow, sort_by="atom_transfer")
            self.assertEqual(amounts(net, "H4N", "H3N"), (105, 420))
            self.assertEqual(int(net.self_loop.sum()), 0)
            loops = filter_transfer_flow(flow, include_self_loops=True)
            self.assertEqual(int(loops[loops.self_loop == 1]["count"].sum()), 117)
            for flags in [
                ("--no-rings",),
                ("--no-track-reactions",),
                ("--no-rings", "--no-track-reactions"),
            ]:
                subset = analyze("".join(flags), *flags)
                self.assertEqual(
                    subset.tracks_reactions, "--no-track-reactions" not in flags
                )
                self.assertEqual(subset.counts_rings, "--no-rings" not in flags)
                self.assertEqual(bundle.molecules, subset.molecules)


if __name__ == "__main__":
    unittest.main()
