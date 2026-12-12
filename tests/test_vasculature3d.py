"""Tests for the inferred vasculature scaffold and its page packing."""
from __future__ import annotations

import base64
import json
import sys
import unittest
import zlib
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from refbrain import vasculature_synth as vs  # noqa: E402
from refbrain import vasculature3d as v3  # noqa: E402


def make_tree(n_leaf: int = 16, volume_mm3: float = 4.0, seed: int = 5):
    return vs.build_region_tree(
        region_id="RB:STR:TEST:1", acronym="TEST", volume_mm3=volume_mm3,
        centroid_um=(2000.0, 2000.0, 2000.0), radius_um=1000.0, n_leaf=n_leaf,
        seed=seed, cbf=1.0, cbf_group="default")


class MurrayLawTests(unittest.TestCase):
    def test_every_bifurcation_obeys_the_cube_law(self):
        tree = make_tree(n_leaf=32)
        children = {}
        for v in tree.arterial:
            if v.parent:
                children.setdefault(v.parent, []).append(v)
        self.assertTrue(children)
        for pid, kids in children.items():
            parent = next(v for v in tree.arterial if v.vessel_id == pid)
            self.assertAlmostEqual(sum(k.diameter_um ** 3 for k in kids),
                                   parent.diameter_um ** 3, places=9)

    def test_diameters_decrease_towards_the_capillaries(self):
        tree = make_tree(n_leaf=32)
        for v in tree.arterial:
            kids = [k for k in tree.arterial if k.parent == v.vessel_id]
            for k in kids:
                self.assertLess(k.diameter_um, v.diameter_um)

    def test_terminal_segment_reaches_the_measured_capillary_calibre(self):
        tree = make_tree(n_leaf=16)
        leaves = [v for v in tree.arterial if v.generation == max(x.generation for x in tree.arterial)]
        for v in leaves:
            self.assertAlmostEqual(v.diameter_um, vs.MEASURED["diameter_median_um"], places=9)

    def test_inlet_diameter_is_murray_from_the_capillary(self):
        for n in (8, 27, 64):
            tree = make_tree(n_leaf=n)
            expected = vs.MEASURED["diameter_median_um"] * n ** (1 / 3)
            self.assertAlmostEqual(tree.inlet_diameter_um, expected, places=6)


class FlowTests(unittest.TestCase):
    def test_flow_splits_by_downstream_leaf_count(self):
        tree = make_tree(n_leaf=16)
        total = tree.tree_flow_nl_min
        self.assertAlmostEqual(sum(v.flow_nl_min for v in tree.arterial
                                   if v.generation == 0), total, places=9)
        for v in tree.arterial:
            self.assertAlmostEqual(v.flow_nl_min, total * v.n_leaves / tree.n_leaf, places=9)

    def test_tree_flow_equals_pressure_gap_over_resistance(self):
        tree = make_tree(n_leaf=24)
        r = vs._tree_resistance(tree.arterial)
        expected = vs.ASSUMED["capillary_pressure_mmhg"] / 2.0 / r
        self.assertAlmostEqual(tree.tree_flow_nl_min, expected, places=6)

    def test_venous_tree_carries_more_than_the_arterial_tree(self):
        tree = make_tree(n_leaf=24)
        venous = tree.venous[0].flow_nl_min
        self.assertGreater(venous, tree.tree_flow_nl_min)

    def test_coverage_fraction_is_small_and_positive(self):
        tree = make_tree(n_leaf=16, volume_mm3=8.0)
        self.assertGreater(tree.coverage_fraction, 0.0)
        self.assertLess(tree.coverage_fraction, 0.5)

    def test_capillary_velocity_lands_in_the_physiological_band(self):
        # the reference velocity comes from observed density, not from the scaffold
        v = vs.DERIVED["capillary_reference_velocity_mm_s"]
        self.assertGreater(v, 0.3)
        self.assertLess(v, 1.0)
        for vol in (1.0, 8.0, 40.0):
            tree = make_tree(n_leaf=32, volume_mm3=vol)
            self.assertGreater(tree.capillary_velocity_mm_s, 0.2)
            self.assertLess(tree.capillary_velocity_mm_s, 1.5)

    def test_reynolds_stays_laminar(self):
        tree = make_tree(n_leaf=64, volume_mm3=30.0)
        self.assertLess(max(v.reynolds for v in tree.arterial), 1.0)


class TreeShapeTests(unittest.TestCase):
    def test_segment_count_matches_leaf_count(self):
        for n in (2, 8, 27, 64):
            tree = make_tree(n_leaf=n)
            self.assertEqual(len(tree.arterial), 2 * n - 1)
            self.assertEqual(len(tree.venous), 2 * n - 1)

    def test_all_segments_have_positive_length_and_status(self):
        tree = make_tree(n_leaf=16)
        for v in tree.vessels:
            self.assertGreater(v.length_um, 0.0)
            self.assertEqual(v.status, "inferred")

    def test_tree_stays_near_the_region(self):
        tree = make_tree(n_leaf=32, volume_mm3=8.0)
        centre = np.array([2000.0, 2000.0, 2000.0])
        pts = np.array([v.b for v in tree.arterial] + [v.a for v in tree.arterial])
        reach = np.linalg.norm(pts - centre, axis=1).max()
        # path_to_radius_ratio caps the winding path; allow 2x the straight budget
        self.assertLess(reach, 1000.0 * vs.ASSUMED["path_to_radius_ratio"] * 2.0)

    def test_seed_is_deterministic(self):
        a = make_tree(n_leaf=16, seed=11)
        b = make_tree(n_leaf=16, seed=11)
        c = make_tree(n_leaf=16, seed=12)
        self.assertEqual([v.a for v in a.arterial], [v.a for v in b.arterial])
        self.assertNotEqual([v.a for v in a.arterial], [v.a for v in c.arterial])

    def test_venous_mirror_starts_on_the_opposite_side(self):
        tree = make_tree(n_leaf=16)
        centre = np.array([2000.0, 2000.0, 2000.0])
        art = np.array(tree.arterial[0].a) - centre
        ven = np.array(tree.venous[0].a) - centre
        self.assertLess(float(np.dot(art, ven)), 0.0)


class AllocationTests(unittest.TestCase):
    def test_leaves_are_monotone_in_volume_and_inside_the_budget(self):
        leaves = vs.allocate_leaves([40.0, 10.0, 4.0, 1.0], budget_vessels=40000)
        self.assertEqual(len(leaves), 4)
        self.assertEqual(leaves, sorted(leaves, reverse=True))
        self.assertGreaterEqual(min(leaves), 4)
        self.assertLessEqual(sum(4 * n - 2 for n in leaves), 40000)

    def test_small_budget_forces_a_smaller_tree_than_the_cap(self):
        tight = vs.allocate_leaves([40.0] + [1.0] * 39, budget_vessels=4000)
        loose = vs.allocate_leaves([40.0] + [1.0] * 39, budget_vessels=400000)
        self.assertLess(max(tight), max(loose))

    def test_every_region_gets_at_least_one_leaf(self):
        leaves = vs.allocate_leaves([0.0, 0.0, 0.0], budget_vessels=1000)
        self.assertTrue(all(n >= 4 for n in leaves))

    def test_total_vessels_respects_the_budget(self):
        regions = [
            {"region_id": f"R{i}", "acronym": "X", "volume_mm3": 10.0 - i,
             "centroid_um": (1000.0 * i, 0.0, 0.0), "radius_um": 500.0,
             "seed": i, "ancestors": []}
            for i in range(8)
        ]
        built = vs.build_all(regions, budget_vessels=4000)
        self.assertLessEqual(built["n_vessels"], 4000)
        self.assertEqual(built["n_regions"], 8)


class CbfGroupTests(unittest.TestCase):
    def test_most_specific_group_wins(self):
        self.assertEqual(vs.cbf_for(["CH", "grey"], "Isocortex")[1], "Isocortex")
        self.assertEqual(vs.cbf_for(["CH", "grey"], "CTX")[1], "default")
        self.assertEqual(vs.cbf_for(["HPF", "CH"], "DG-mo")[1], "HPF")
        self.assertEqual(vs.cbf_for(["fiber tracts", "root"], "ccb")[1], "fiber tracts")

    def test_white_matter_gets_a_lower_perfusion_than_grey(self):
        self.assertLess(vs.cbf_for(["fiber tracts"], "ccb")[0],
                        vs.cbf_for(["Isocortex"], "SSp5")[0])


class ViscosityTests(unittest.TestCase):
    def test_viscosity_follows_the_classic_minimum_near_seven_microns(self):
        eta = [vs.viscosity_cp(d) for d in (3, 4, 5, 6, 7, 8, 10, 20, 60, 500)]
        self.assertGreater(eta[0], eta[3])           # Fahraeus-Lindqvist drop
        self.assertGreater(eta[-1], min(eta))        # and the rise above ~100 um
        self.assertGreater(min(eta), 1.0)

    def test_haematocrit_changes_viscosity(self):
        self.assertGreater(vs.viscosity_cp(10.0, 0.60), vs.viscosity_cp(10.0, 0.30))


class PackingTests(unittest.TestCase):
    def setUp(self):
        self.tree = make_tree(n_leaf=16)
        self.packed = v3.pack_vessels([self.tree], 50.0, (64, 64, 64), (0.0, 0.0, 0.0))

    def _decode(self, key, dtype, shape):
        raw = zlib.decompress(base64.b64decode(self.packed[key]))
        return np.frombuffer(raw, dtype=dtype).reshape(shape)

    def test_arrays_have_one_row_per_segment(self):
        n = self.packed["n_vessels"]
        self.assertEqual(n, len(self.tree.vessels))
        xyz = self._decode("xyz_b64", "<i2", (n, 6))
        ktg = self._decode("kind_tree_gen_b64", "<u2", (n, 3))
        dia = self._decode("diameter_b64", "<u2", (n,))
        self.assertEqual(ktg.shape[0], n)
        self.assertEqual(dia.shape[0], n)
        self.assertTrue(np.all(xyz >= -32768))

    def test_diameter_round_trips_within_a_tenth_of_a_micron(self):
        n = self.packed["n_vessels"]
        dia = self._decode("diameter_b64", "<u2", (n,)) / 10.0
        src = np.array([v.diameter_um for v in self.tree.vessels])
        self.assertTrue(np.allclose(dia, src, atol=0.05))

    def test_flow_quantisation_round_trips(self):
        n = self.packed["n_vessels"]
        fq = self._decode("flow_b64", "<i2", (n,))
        flow = np.sign(fq) * (10 ** (np.abs(fq) / 200.0) - 1) / 1000.0
        src = np.array([v.flow_nl_min for v in self.tree.vessels])
        self.assertTrue(np.allclose(flow, src, rtol=0.02, atol=1e-3))

    def test_kind_tree_generation_columns(self):
        n = self.packed["n_vessels"]
        ktg = self._decode("kind_tree_gen_b64", "<u2", (n, 3))
        kinds = ktg[:, 0]
        self.assertEqual(int((kinds == 0).sum()), len(self.tree.arterial))
        self.assertEqual(int((kinds == 1).sum()), len(self.tree.venous))
        self.assertTrue(np.all(ktg[:, 1] == 0))       # single tree -> tree index 0


class RegionTableTests(unittest.TestCase):
    def test_overlapping_labels_are_excluded_because_voxels_partition(self):
        index = np.zeros((8, 8, 8), dtype=np.uint32)
        index[:4] = 111
        index[4:] = 222
        index[0, 0, 0] = 0
        index[7, 7, 7] = 997          # Allen root, must never host a tree
        rows = v3.region_table(index, _FakeCon(), spacing_um=50.0, min_volume_mm3=0.0)
        ids = {r["allen_id"] for r in rows}
        self.assertEqual(ids, {111, 222})
        for r in rows:
            # centroid comes back in micrometres of the voxel frame, not in indices
            self.assertGreater(max(r["centroid_um"]), 100.0)
            self.assertEqual(r["n_voxels"], int((index == r["allen_id"]).sum()))

    def test_small_labels_are_dropped(self):
        index = np.zeros((8, 8, 8), dtype=np.uint32)
        index[:7] = 111
        index[7, 7, 7] = 222
        rows = v3.region_table(index, _FakeCon(), spacing_um=50.0, min_volume_mm3=0.01)
        self.assertEqual([r["allen_id"] for r in rows], [111])

    def test_excluded_ancestor_removes_the_region(self):
        index = np.zeros((8, 8, 8), dtype=np.uint32)
        index[:4] = 111
        index[4:] = 222
        keeps = v3.region_table(index, _FakeCon(), spacing_um=50.0, min_volume_mm3=0.0)
        self.assertEqual(sorted(r["allen_id"] for r in keeps), [111, 222])
        rows = v3.region_table(index, _FakeCon(), spacing_um=50.0, min_volume_mm3=0.0,
                               exclude_ancestors=("fiber tracts",))
        self.assertEqual([r["allen_id"] for r in rows], [111])

    def test_no_region_can_overlap_another(self):
        index = np.zeros((8, 8, 8), dtype=np.uint32)
        index[:4] = 111
        index[4:] = 222
        rows = v3.region_table(index, _FakeCon(), spacing_um=50.0, min_volume_mm3=0.0)
        counted = sum(r["n_voxels"] for r in rows)
        self.assertEqual(counted, int((index > 0).sum()))


class LabelBBoxTests(unittest.TestCase):
    """The section readout needs a per-label bounding box in grid coordinates."""

    def test_bbox_covers_only_that_label(self):
        from refbrain import brain3d
        index = np.zeros((12, 12, 12), dtype=np.uint32)
        index[2:6, 3:9, 1:7] = 111
        index[8:11, 8:11, 8:11] = 222
        boxes = brain3d.label_bboxes(index, {111, 222})
        self.assertEqual(boxes["111"], [2, 3, 1, 5, 8, 6])
        self.assertEqual(boxes["222"], [8, 8, 8, 10, 10, 10])

    def test_labels_outside_the_keep_set_are_skipped(self):
        from refbrain import brain3d
        index = np.zeros((8, 8, 8), dtype=np.uint32)
        index[1:3] = 111
        index[5:7] = 222
        boxes = brain3d.label_bboxes(index, {111})
        self.assertEqual(list(boxes), ["111"])


class MaskAwareGrowthTests(unittest.TestCase):
    """The tree must follow the region's real shape, not a sphere around it."""

    @staticmethod
    def _volume():
        v = np.zeros((40, 40, 40), dtype=np.uint32)
        v[8:32, 8:32, 8:32] = 5            # a 24^3 voxel cube at 50 um = 1.2 mm
        return v

    @staticmethod
    def _sheet():
        v = np.zeros((60, 60, 60), dtype=np.uint32)
        v[6:54, 28:32, 6:54] = 7           # 48 x 4 x 48 voxels = 2.4 x 0.2 x 2.4 mm sheet
        return v

    def _build(self, volume, label, n_leaf=32):
        mask = vs.RegionMask(volume == label, 50.0)
        pts = np.argwhere(volume == label)
        cen = pts.mean(axis=0) * 50.0
        d2 = ((pts - pts.mean(axis=0)) ** 2).sum(axis=1)
        anchor = pts[int(np.argmin(d2))] * 50.0
        return vs.build_region_tree("R", "T", len(pts) * 125e-9, tuple(cen), 400.0,
                                    n_leaf, 3, 1.0, "default", mask=mask,
                                    anchor_um=tuple(anchor)), mask

    def test_most_endpoints_stay_inside_the_label(self):
        tree, mask = self._build(self._volume(), 5)
        inside = sum(1 for v in tree.vessels if mask.inside(np.asarray(v.b)))
        frac = inside / len(tree.vessels)
        self.assertGreater(frac, 0.95, f"only {frac:.1%} of endpoints inside the region")

    def test_tree_fills_a_thin_sheet_without_leaving_it(self):
        tree, mask = self._build(self._sheet(), 7, n_leaf=16)
        zs = [v.b[1] for v in tree.vessels]
        # the sheet is 4 voxels = 200 um thick in DV, so the tree must not escape it
        self.assertLessEqual(max(zs) - min(zs), 200.0 + 60.0)
        inside = sum(1 for v in tree.vessels if mask.inside(np.asarray(v.b)))
        self.assertGreater(inside / len(tree.vessels), 0.9)
        # and it should run along the sheet, not collapse to a stub
        self.assertGreater(tree.total_length_um, 2000.0)

    def test_growth_axis_is_the_longest_one(self):
        tree, _ = self._build(self._sheet(), 7, n_leaf=16)
        span = np.ptp(np.array([v.a for v in tree.arterial]), axis=0)
        self.assertGreater(span[0] + span[2], 4 * max(span[1], 200.0))

    def test_every_segment_has_positive_length_so_resistance_is_finite(self):
        tree, _ = self._build(self._volume(), 5, n_leaf=16)
        self.assertTrue(all(v.length_um > 0.0 for v in tree.vessels))
        self.assertGreater(vs._tree_resistance(tree.arterial), 0.0)
        self.assertGreater(tree.tree_flow_nl_min, 0.0)

    def test_region_table_anchor_lies_inside_the_label(self):
        index = np.zeros((20, 20, 20), dtype=np.uint32)
        index[4:16, 4:16, 4:16] = 111      # cube
        index[4, 4:16, 4:16] = 0           # carve a notch so the centroid is still inside
        rows = v3.region_table(index, _FakeCon(), spacing_um=50.0, min_volume_mm3=0.0)
        row = next(r for r in rows if r["allen_id"] == 111)
        ax, ay, az = (int(round(c / 50.0)) for c in row["anchor_um"])
        self.assertEqual(int(index[ax, ay, az]), 111)

    def test_anchor_handles_a_centroid_outside_the_label(self):
        # a thin C shape: its centroid falls in the notch, outside the label
        index = np.zeros((30, 30, 30), dtype=np.uint32)
        index[5:25, 5:9, 5:25] = 222
        index[5:25, 21:25, 5:25] = 222
        index[5:9, 5:25, 5:25] = 222
        rows = v3.region_table(index, _FakeCon(), spacing_um=50.0, min_volume_mm3=0.0)
        row = next(r for r in rows if r["allen_id"] == 222)
        cx, cy, cz = (int(round(c / 50.0)) for c in row["centroid_um"])
        self.assertEqual(int(index[cx, cy, cz]), 0)          # centroid is outside
        ax, ay, az = (int(round(c / 50.0)) for c in row["anchor_um"])
        self.assertEqual(int(index[ax, ay, az]), 222)        # anchor is inside


class _FakeCon:
    """Minimal stand-in for sqlite3.Connection used by region_table."""

    ROWS = [
        (111, "AAA", "region a", "sid:1", "sid:grey", "#112233"),
        (222, "BBB", "region b", "sid:2", "sid:wm", "#445566"),
        (9002, "grey", "grey", "sid:grey", "sid:root", "#888888"),
        (9001, "fiber tracts", "fiber tracts", "sid:wm", "sid:root", "#777777"),
        (997, "root", "root", "sid:root", None, "#ffffff"),
    ]

    def execute(self, sql, *_args):
        return [dict(zip(("allen_id", "acronym", "name", "structure_id", "parent_id",
                          "color_hex"), row)) for row in self.ROWS]


if __name__ == "__main__":
    unittest.main()
