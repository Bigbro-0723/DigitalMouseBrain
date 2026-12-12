"""Tests for the voxel-surface mesher and its browser packing."""
from __future__ import annotations

import base64
import sys
import unittest
import zlib
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from refbrain import mesh3d  # noqa: E402


def two_block_volume() -> np.ndarray:
    """4x4x4 grid: label 7 in the low half of AP, label 9 in the high half."""
    vol = np.zeros((4, 4, 4), dtype=np.uint32)
    vol[:2, :, :] = 7
    vol[2:, :, :] = 9
    return vol


class SurfaceExtractionTests(unittest.TestCase):
    def test_interface_faces_are_not_flagged_outer(self):
        mesh = mesh3d.build_surface(two_block_volume(), spacing_um=50.0, min_volume_mm3=0.0)
        self.assertGreater(mesh.rects.shape[0], 0)
        # two labels fill the whole array, so nothing touches label 0: every face
        # emitted is the single internal 7|9 interface (4 rows of one run each)
        self.assertTrue(np.all((mesh.rects[:, 0] & 0x80) == 0))
        self.assertEqual(mesh.rects.shape[0], 4)

    def test_internal_face_between_two_labels_kept(self):
        mesh = mesh3d.build_surface(two_block_volume(), spacing_um=50.0, min_volume_mm3=0.0)
        ap_faces = mesh.rects[(mesh.rects[:, 0] & 0x7F) == 0]
        interface = ap_faces[ap_faces[:, 1] == 2]
        # merging is 1-D along the last in-plane axis, so a 4x4 plane is 4 quads
        self.assertEqual(interface.shape[0], 4)
        self.assertEqual(sorted(int(x) for x in interface[:, 2]), [0, 1, 2, 3])
        self.assertTrue(np.all(interface[:, 4] == 4))
        self.assertTrue(np.all((interface[:, 0] & 0x80) == 0))

    def test_runs_merge_along_the_last_axis(self):
        mesh = mesh3d.build_surface(two_block_volume(), spacing_um=50.0, min_volume_mm3=0.0)
        for axis in range(3):
            planes = np.unique(mesh.rects[(mesh.rects[:, 0] & 0x7F) == axis][:, 1])
            for plane in planes:
                sel = mesh.rects[((mesh.rects[:, 0] & 0x7F) == axis) & (mesh.rects[:, 1] == plane)]
                self.assertEqual(sel.shape[0], 4)      # 4 rows, one merged run each
                self.assertTrue(np.all(sel[:, 4] == 4))

    def test_min_volume_culls_internal_faces_of_small_labels(self):
        vol = np.zeros((6, 6, 6), dtype=np.uint32)
        vol[1:5, 1:5, 1:5] = 7          # 64 voxels = 0.008 mm3
        vol[0, 0, 0] = 9                # 1 voxel
        fine = mesh3d.build_surface(vol, spacing_um=50.0, min_volume_mm3=0.001)
        self.assertIn(7, set(int(x) for x in fine.quad_labels))
        # above the threshold the 7|9 interface disappears, but the silhouette of
        # the brain is still kept so the outline never develops holes
        coarse = mesh3d.build_surface(vol, spacing_um=50.0, min_volume_mm3=0.5)
        self.assertEqual(int(((coarse.rects[:, 0] & 0x80) == 0).sum()), 0)
        self.assertGreater(int(((coarse.rects[:, 0] & 0x80) != 0).sum()), 0)

    def test_face_count_matches_a_closed_box(self):
        vol = np.zeros((4, 4, 4), dtype=np.uint32)
        vol[1:3, 1:3, 1:3] = 5
        mesh = mesh3d.build_surface(vol, spacing_um=50.0, min_volume_mm3=0.0)
        self.assertEqual(mesh.stats["n_quads"], 12)     # 6 sides x 2 rows x run of 2
        self.assertEqual(mesh.stats["n_triangles"], 24)

    def test_positions_are_centred_and_scaled(self):
        vol = two_block_volume()
        mesh = mesh3d.build_surface(vol, spacing_um=100.0, min_volume_mm3=0.0)
        half = np.asarray(vol.shape, dtype=np.float32) * 100.0 / 2.0
        self.assertLessEqual(np.abs(mesh.positions).max(), float(half.max()) + 1e-3)
        # grid units 0..4 map to -half..+half, so the mean must sit at 0 +- a voxel
        self.assertLessEqual(abs(float(mesh.positions.mean())), 100.0 + 1e-3)

    def test_stats_report_label_counts(self):
        mesh = mesh3d.build_surface(two_block_volume(), spacing_um=50.0, min_volume_mm3=0.0)
        self.assertEqual(mesh.stats["n_labels_in_volume"], 2)
        self.assertEqual(mesh.stats["n_labels_kept"], 2)
        self.assertEqual(mesh.stats["n_quads"], mesh.rects.shape[0])

    def test_empty_volume_does_not_crash(self):
        mesh = mesh3d.build_surface(np.zeros((3, 3, 3), dtype=np.uint32),
                                    spacing_um=50.0, min_volume_mm3=0.0)
        self.assertEqual(mesh.stats["n_quads"], 0)
        self.assertEqual(mesh3d.pack(mesh, [])["n_faces"], 0)


class PackingTests(unittest.TestCase):
    def _unpack(self, packed):
        stride = 10 if packed["label_width"] == 1 else 11
        raw = zlib.decompress(base64.b64decode(packed["faces_b64"]))
        self.assertEqual(len(raw), packed["n_faces"] * stride)
        arr = np.frombuffer(raw, dtype=np.uint8).reshape(-1, stride)
        axis = arr[:, 0] & 0x7F
        plane = arr[:, 1:3].copy().view("<u2").ravel()
        u0 = arr[:, 3:5].copy().view("<u2").ravel()
        v0 = arr[:, 5:7].copy().view("<u2").ravel()
        run = arr[:, 7:9].copy().view("<u2").ravel()
        if stride == 10:
            lab = arr[:, 9].astype(np.uint16)
        else:
            lab = arr[:, 9:11].copy().view("<u2").ravel()
        return np.stack([axis, plane, u0, v0, run], axis=1), lab

    def test_roundtrip_rebuilds_the_same_rects(self):
        vol = two_block_volume()
        vol[0, 0, 0] = 3
        mesh = mesh3d.build_surface(vol, spacing_um=50.0, min_volume_mm3=0.0)
        labels = sorted(set(int(x) for x in mesh.quad_labels))
        packed = mesh3d.pack(mesh, labels)
        rects, lab_index = self._unpack(packed)
        self.assertTrue(np.array_equal(rects, mesh.rects[:, :5].astype(np.int64)))
        self.assertEqual([labels[i] for i in lab_index], mesh.quad_labels.tolist())

    def test_wide_labels_above_256(self):
        mesh = mesh3d.build_surface(two_block_volume(), spacing_um=50.0, min_volume_mm3=0.0)
        packed = mesh3d.pack(mesh, list(range(400)))
        self.assertEqual(packed["label_width"], 2)
        self.assertIn("11 bytes/face", packed["encoding"])

    def test_outer_flag_survives_packing(self):
        mesh = mesh3d.build_surface(two_block_volume(), spacing_um=50.0, min_volume_mm3=0.0)
        labels = sorted(set(int(x) for x in mesh.quad_labels))
        packed = mesh3d.pack(mesh, labels)
        stride = 10 if packed["label_width"] == 1 else 11
        raw = zlib.decompress(base64.b64decode(packed["faces_b64"]))
        arr = np.frombuffer(raw, dtype=np.uint8).reshape(-1, stride)
        outer_src = (mesh.rects[:, 0] & 0x80) != 0
        outer_out = (arr[:, 0] & 0x80) != 0
        self.assertTrue(np.array_equal(outer_src, outer_out))


if __name__ == "__main__":
    unittest.main()
