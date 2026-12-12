import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from refbrain import ids  # noqa: E402


class IdTests(unittest.TestCase):
    def test_structure_id_is_deterministic(self):
        self.assertEqual(ids.structure_id(322), ids.structure_id(322))
        self.assertEqual(ids.structure_id(322), "RB:STR:CCF2017:322")

    def test_segment_and_node_ids_are_distinct_and_stable(self):
        a = ids.segment_id(1)
        b = ids.segment_id(2)
        self.assertNotEqual(a, b)
        self.assertEqual(a, ids.segment_id(1))
        self.assertTrue(a.startswith("RB:VES:"))
        self.assertTrue(ids.node_id(1).startswith("RB:VND:"))

    def test_evidence_ids_depend_on_content_not_order(self):
        e1 = ids.evidence_id("vessel_segment", {"entity": "a", "kind": "vessel_segment", "src": "s", "ver": "1", "status": "observed"})
        e2 = ids.evidence_id("vessel_segment", {"status": "observed", "ver": "1", "src": "s", "kind": "vessel_segment", "entity": "a"})
        e3 = ids.evidence_id("vessel_segment", {"entity": "b", "kind": "vessel_segment", "src": "s", "ver": "1", "status": "observed"})
        self.assertEqual(e1, e2)
        self.assertNotEqual(e1, e3)
        self.assertRegex(e1, r"^RB:EVD:vessel_segment:[0-9a-f]{12}$")


if __name__ == "__main__":
    unittest.main()
