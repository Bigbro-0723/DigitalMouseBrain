import math
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from refbrain.vascular import VascularNetwork  # noqa: E402

RAW = ROOT / "data" / "raw" / "Boas2014_brain_network.dat"

SYNTH = """synthetic 3-4-5 network
10 10 10 box dimensions in microns
1 1 1 number of tissue points in x,y,z directions
10\touter bound distance
100\tmax. segment length
4\tmaximum number of segments per node
2\ttotal number of segments
SegName Type StartNode EndNode Diam   Flow[nl/min]    Hd
1 5 1 2 4.0 0.0 0.4
2 5 2 3 2.0 0.0 0.4
3  number of nodes
Name    x       y       z
1 0 0 0
2 3 4 0
3 3 4 10
"""


class SyntheticNetworkTests(unittest.TestCase):
    def test_length_and_radius_units(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "network.dat"
            path.write_text(SYNTH)
            net = VascularNetwork(path)
        # first segment: 3-4-5 triangle legs in the XY plane -> 5 um
        self.assertAlmostEqual(net.length_um(net.segments[1]), 5.0)
        self.assertAlmostEqual(net.segments[1].radius_um, 2.0)
        self.assertAlmostEqual(net.surface_area_um2(net.segments[1]), math.pi * 4.0 * 5.0)
        self.assertEqual(net.degree(1), 1)
        self.assertEqual(net.degree(2), 2)

    def test_detail_lists_neighbours(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "network.dat"
            path.write_text(SYNTH)
            net = VascularNetwork(path)
        detail = net.segment_detail("RB:VES:BOAS2014-AMIRA:1")
        self.assertEqual([n["node_id"] for n in detail["nodes"]],
                         ["RB:VND:BOAS2014-AMIRA:1", "RB:VND:BOAS2014-AMIRA:2"])
        self.assertEqual(detail["adjacent_segments"], [2])
        self.assertAlmostEqual(detail["geometry"]["length_um"], 5.0)


@unittest.skipUnless(RAW.exists(), "real network file not downloaded")
class RealNetworkTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.net = VascularNetwork(RAW)

    def test_counts_match_header(self):
        self.assertEqual(len(self.net.segments), 4870)
        self.assertEqual(len(self.net.nodes), 4088)
        self.assertEqual(self.net.header["n_segments_declared"], 4870)

    def test_all_segments_have_positive_geometry(self):
        lengths = [self.net.length_um(s) for s in self.net.segments.values()]
        diams = [s.diameter_um for s in self.net.segments.values()]
        self.assertTrue(all(l > 0 for l in lengths))
        self.assertGreater(min(diams), 0)
        self.assertLess(max(diams), 60)  # pial arteries in a 610 um block

    def test_degree_sum_matches_segment_count(self):
        self.assertEqual(sum(self.net.degree(n) for n in self.net.nodes), 2 * len(self.net.segments))

    def test_detail_reports_units_and_sources(self):
        detail = self.net.segment_detail("RB:VES:BOAS2014-AMIRA:1")
        self.assertIn("length_um", detail["geometry"])
        self.assertIn("radius_um", detail["geometry"])
        self.assertEqual(len(detail["nodes"]), 2)


if __name__ == "__main__":
    unittest.main()
