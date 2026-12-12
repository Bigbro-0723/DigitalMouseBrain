import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from refbrain import store, wholebrain  # noqa: E402

DB = ROOT / "data" / "derived" / "refbrain.sqlite"
DERIVED = ROOT / "data" / "derived"


@unittest.skipUnless(DB.exists(), "store not built")
class WholeBrainAtlasTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.con = store.connect(DB)
        cls.index = store.load_label_index(DERIVED)
        cls.table = wholebrain.label_table(cls.con)

    def test_covers_whole_brain_not_one_region(self):
        labelled = self.index > 0
        # the annotated volume spans the full AP axis, not just one cortical block
        occupied_ap = np.nonzero(labelled.any(axis=(1, 2)))[0]
        self.assertGreater((occupied_ap.max() - occupied_ap.min()) * wholebrain.SPACING_UM, 10_000)
        self.assertGreater(len(np.unique(self.index)), 600)

    def test_orientation_dorsal_is_axis1_zero(self):
        """DV increases ventrally: hippocampus sits dorsal to striatum which sits
        dorsal to thalamus and hypothalamus (all centroids from the volume)."""
        def dv(acr):
            r = self.con.execute("SELECT centroid_dv_um FROM structures WHERE acronym=?", (acr,)).fetchone()
            self.assertIsNotNone(r["centroid_dv_um"], f"{acr} has no own voxels")
            return r["centroid_dv_um"]

        self.assertLess(dv("CA1"), dv("CP"))
        self.assertLess(dv("CP"), dv("TH"))
        self.assertLess(dv("TH"), dv("LA"))
        self.assertLess(dv("LA"), dv("HY"))

    def test_ml_axis_is_the_symmetric_one(self):
        """Every bilateral structure has its centroid on the ML midline at 5.7 mm."""
        for acr in ("CP", "CA1", "HY", "MOB", "TH", "PIR"):
            r = self.con.execute("SELECT centroid_ml_um FROM structures WHERE acronym=?", (acr,)).fetchone()
            if r["centroid_ml_um"] is None:
                continue
            self.assertAlmostEqual(r["centroid_ml_um"], 5700.0, delta=150.0, msg=acr)

    def test_rendered_slices_have_correct_row_orientation(self):
        """Row 0 of a sagittal slice must be dorsal and row 0 of a horizontal slice
        must be anterior: check the modal label of the first and last data rows
        against the atlas centroids."""
        def modal_acr(arr, row):
            vals = arr[row][arr[row] > 0]
            if vals.size == 0:
                return None
            return self.table[int(np.bincount(vals).argmax())]["acronym"]

        def centroid(acr, axis):
            r = self.con.execute(
                f"SELECT centroid_{axis}_um FROM structures WHERE acronym=?", (acr,)).fetchone()
            return r[f"centroid_{axis}_um"] if r else None

        sag = wholebrain._slice(self.index, "sagittal", int(6.6 / .1))
        top, bottom = modal_acr(sag, 8), modal_acr(sag, sag.shape[0] - 9)
        self.assertIsNotNone(top)
        self.assertIsNotNone(bottom)
        self.assertLess(centroid(top, "dv"), 2500.0, f"top row label {top} is not dorsal")
        self.assertGreater(centroid(bottom, "dv"), 4000.0, f"bottom row label {bottom} is not ventral")

        hor = wholebrain._slice(self.index, "horizontal", int(4.6 / .1))
        front, back = modal_acr(hor, 8), modal_acr(hor, hor.shape[0] - 9)
        self.assertLess(centroid(front, "ap"), 5000.0, f"first row label {front} is not anterior")
        self.assertGreater(centroid(back, "ap"), 8000.0, f"last row label {back} is not posterior")

    def test_ap_anterior_is_axis0_zero(self):
        """Olfactory bulb must sit at the very anterior end, cerebellum at the posterior."""
        mob = next(k for k, v in self.table.items() if v["acronym"] == "MOB")
        cb = next(k for k, v in self.table.items() if v["acronym"] == "SIM")
        ap_mob = np.nonzero((self.index == mob).any(axis=(1, 2)))[0]
        ap_cb = np.nonzero((self.index == cb).any(axis=(1, 2)))[0]
        self.assertLess(ap_mob.mean(), ap_cb.mean())

    def test_left_right_mirror_symmetry(self):
        """ML is the mirror axis: flipping axis 2 must give the highest agreement."""
        scores = {}
        for ax in range(3):
            scores[ax] = float((self.index == np.flip(self.index, axis=ax)).mean())
        self.assertEqual(max(scores, key=scores.get), 2, scores)

    def test_slice_packing_roundtrip(self):
        slices, ids = wholebrain.pack_slices(self.index, "coronal", 4)
        self.assertEqual(len(slices), 4)
        s = slices[0]
        raw = np.frombuffer(__import__("base64").b64decode(s["labels"]), dtype="<u2")
        original = wholebrain._slice(self.index, "coronal", s["index"]).reshape(-1)
        self.assertEqual(raw.shape, original.shape)
        decoded = np.array(ids, dtype=np.int64)[raw]
        np.testing.assert_array_equal(decoded, original)

    def test_every_pixel_maps_to_a_known_label(self):
        payload = wholebrain.build_payload(self.con, DERIVED, slices_per_plane=3)
        ids = set(payload["label_ids"])
        for plane, slices in payload["planes"].items():
            for s in slices:
                for lab in np.unique(np.frombuffer(
                        __import__("base64").b64decode(s["labels"]), dtype="<u2")):
                    self.assertIn(int(payload["label_ids"][lab]), ids)
                    if int(payload["label_ids"][lab]) != 0:
                        self.assertIn(str(int(payload["label_ids"][lab])), payload["labels"])

    def test_labels_carry_colour_and_volume(self):
        meta = self.table[672]      # CP
        self.assertEqual(meta["acronym"], "CP")
        self.assertGreater(meta["volume_mm3"], 1.0)
        self.assertEqual(len(meta["color"]), 3)

    def test_slices_avoid_empty_margins(self):
        payload = wholebrain.build_payload(self.con, DERIVED, slices_per_plane=6)
        for plane, slices in payload["planes"].items():
            self.assertTrue(all(s["labelled_fraction"] > 0.05 for s in slices), plane)


if __name__ == "__main__":
    unittest.main()
