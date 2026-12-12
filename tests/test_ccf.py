import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from refbrain.ccf import AnnotationIndex, StructureGraph  # noqa: E402

RAW = ROOT / "data" / "raw"
DERIVED = ROOT / "data" / "derived"


@unittest.skipUnless((RAW / "annotation_10.nrrd").exists(), "annotation not downloaded")
class AnnotationTests(unittest.TestCase):
    def test_header_constants(self):
        index = AnnotationIndex(RAW / "annotation_10.nrrd")
        self.assertEqual(index.shape, (1320, 800, 1140))
        self.assertEqual(index.spacing, (10.0, 10.0, 10.0))

    def test_label_index_matches_full_volume_at_sampled_voxels(self):
        index = AnnotationIndex(RAW / "annotation_10.nrrd")
        coarse = np.load(DERIVED / "label_index_100um.npy")
        rng = np.random.default_rng(0)
        hits = total = 0
        for _ in range(200):
            i, j, k = rng.integers(0, coarse.shape[0]), rng.integers(0, coarse.shape[1]), rng.integers(0, coarse.shape[2])
            if coarse[i, j, k] == 0:
                continue
            total += 1
            hits += int(index.array[i * 10, j * 10, k * 10] == coarse[i, j, k])
        self.assertGreater(total, 50)
        self.assertGreaterEqual(hits / total, 0.95)


@unittest.skipUnless((RAW / "allen_ccf2017_structure_graph.json").exists(), "ontology not downloaded")
class StructureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.graph = StructureGraph(RAW / "allen_ccf2017_structure_graph.json")

    def test_size_and_root(self):
        self.assertEqual(len(self.graph), 1327)
        self.assertEqual(self.graph.flat[997].acronym, "root")

    def test_ssp_hierarchy(self):
        ssp = self.graph.by_acronym["SSp"]
        kids = {self.graph.flat[c].acronym for c in ssp.children}
        self.assertIn("SSp-bfd", kids)
        path = self.graph.path_string(ssp.allen_id)
        self.assertTrue(path.endswith("SSp"))
        self.assertIn("Isocortex", path)


if __name__ == "__main__":
    unittest.main()
