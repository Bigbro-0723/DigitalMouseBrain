import sqlite3
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from refbrain import store  # noqa: E402

DB = ROOT / "data" / "derived" / "refbrain.sqlite"
DERIVED = ROOT / "data" / "derived"


@unittest.skipUnless(DB.exists(), "store not built")
class StoreTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.con = store.connect(DB)

    def test_row_counts(self):
        counts = {t: self.con.execute(f"SELECT COUNT(*) c FROM {t}").fetchone()["c"]
                  for t in ("structures", "vessels", "vessel_nodes", "evidence", "coverage")}
        self.assertEqual(counts["structures"], 1327)
        self.assertEqual(counts["vessels"], 4870)
        self.assertEqual(counts["vessel_nodes"], 4088)
        self.assertEqual(counts["coverage"], 1327 * 5)

    def test_region_profile_and_coverage(self):
        profile = store.region_profile(self.con, "SSp")
        self.assertGreater(profile["structure"]["volume_um3"], 10e9)
        self.assertEqual(profile["coverage"]["anatomy"]["status"], "data_backed")
        self.assertEqual(profile["coverage"]["cells"]["status"], "not_covered")
        self.assertEqual(profile["coverage"]["vasculature"]["status"], "data_backed")

    def test_region_at_returns_ssp_child(self):
        index = store.load_label_index(DERIVED)
        # pick a voxel that carries an annotation label, then map it back to CCF micrometres
        labels = [981, 201, 1047, 1070, 929]  # SSp-bfd layers
        hits = []
        for lab in labels:
            hits = np.argwhere(index == lab)
            if len(hits):
                break
        self.assertTrue(len(hits) > 0, "no SSp-bfd voxel found in the 100 um index")
        i, j, k = hits[len(hits) // 2]
        hit = store.region_at(self.con, DERIVED, (i + 0.5) * 100, (j + 0.5) * 100, (k + 0.5) * 100)
        self.assertNotEqual(hit["allen_id"], 0)
        chain = "/".join(a["acronym"] for a in [hit["structure"]] + hit["ancestors"])
        self.assertIn("SSp", chain)
        self.assertIn("root", chain)

    def test_vessel_detail_has_units_and_evidence(self):
        detail = store.vessel_detail(self.con, "RB:VES:BOAS2014-AMIRA:1")
        self.assertGreater(detail["segment"]["length_um"], 0)
        self.assertGreater(detail["segment"]["radius_um"], 0)
        self.assertEqual(len(detail["nodes"]), 2)
        statuses = {e["status"] for e in detail["evidence"]}
        self.assertEqual(statuses, {"observed", "derived"})
        self.assertEqual(detail["registration"]["kind"], "region_level_only")

    def test_projections_are_aggregated_and_leaf_only(self):
        rows = store.projections_from(self.con, "SSp", limit=50, leaf_only=True)
        self.assertTrue(rows)
        self.assertTrue(all(r["has_voxels"] for r in rows))
        self.assertTrue(all(r["n_datasets"] >= 1 for r in rows))
        densities = [r["projection_density"] for r in rows]
        self.assertEqual(densities, sorted(densities, reverse=True))

    def test_ids_are_unique_across_tables(self):
        for table, col in (("structures", "structure_id"), ("vessels", "segment_id"),
                           ("vessel_nodes", "node_id"), ("evidence", "evidence_id")):
            n, u = self.con.execute(f"SELECT COUNT(*), COUNT(DISTINCT {col}) FROM {table}").fetchone()
            self.assertEqual(n, u, table)


if __name__ == "__main__":
    unittest.main()
