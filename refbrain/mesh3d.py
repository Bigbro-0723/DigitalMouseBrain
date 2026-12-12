"""Voxel-surface mesher for the CCF annotation volume.

The atlas is a discrete label field, so there is no isosurface to march: the
structural skeleton is the set of faces where two neighbouring voxels carry
different labels (including label 0 = outside the annotated brain).  Those faces
are merged into runs so that a smooth region becomes a few long quads instead of
thousands of 50 um squares.

Output is deliberately plain data (positions + quads + one label per quad) so it
can be shipped to a browser as compressed binary without a mesh library.
"""
from __future__ import annotations

import base64
import zlib
from dataclasses import dataclass

import numpy as np

# Axis order of the annotation volume: 0 = AP, 1 = DV, 2 = ML.
AXIS_NAMES = ("AP", "DV", "ML")


@dataclass
class SurfaceMesh:
    positions: np.ndarray        # (n, 3) float32, micrometres, volume-centred
    quads: np.ndarray            # (m, 4) int32, counter-clockwise vertex indices
    quad_labels: np.ndarray      # (m,) int32, Allen id shown for that quad
    rects: np.ndarray            # (m, 5) int32: axis, plane, u0, v0, run_length
    spacing_um: float
    origin_um: tuple[float, float, float]
    stats: dict

    def to_arrays(self) -> dict:
        return {"positions": self.positions, "quads": self.quads, "labels": self.quad_labels,
                "rects": self.rects}


def _runs(k: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Indices of maximal runs of constant value along the last axis, per row.

    Returns (start_flat_indices, run_value).  Row starts always begin a new run so
    a run never crosses a row boundary.
    """
    flat = k.ravel()
    change = np.ones(k.shape, dtype=bool)
    change[:, 1:] = k[:, 1:] != k[:, :-1]
    starts = np.flatnonzero(change.ravel())
    values = flat[starts]
    return starts, values


def build_surface(volume: np.ndarray, spacing_um: float = 50.0,
                  min_volume_mm3: float = 2.0, include_outside: bool = True,
                  max_quads: int | None = None) -> SurfaceMesh:
    """Extract merged label-boundary quads.

    ``min_volume_mm3`` keeps the payload small: only labels at least that large
    contribute internal faces.  The outer brain surface (label 0 neighbour) is
    kept when ``include_outside`` is true, because it is the silhouette.
    """
    vol = np.ascontiguousarray(volume.astype(np.int32, copy=False))
    voxel_mm3 = (spacing_um / 1000.0) ** 3

    ids, counts = np.unique(vol, return_counts=True)
    volume_mm3 = {int(i): float(c) * voxel_mm3 for i, c in zip(ids, counts)}
    keep = {int(i) for i, c in zip(ids, counts)
            if i != 0 and float(c) * voxel_mm3 >= min_volume_mm3}

    pos_list, quad_list, lab_list, rect_list = [], [], [], []
    vertex_of = {}
    next_vertex = 0
    culled = 0

    def vertex(coord):
        nonlocal next_vertex
        key = (int(coord[0]), int(coord[1]), int(coord[2]))
        idx = vertex_of.get(key)
        if idx is None:
            idx = next_vertex
            vertex_of[key] = idx
            next_vertex += 1
            pos_list.append(key)
        return idx

    for axis in range(3):
        u_axis, v_axis = [a for a in range(3) if a != axis]
        n_plane = vol.shape[axis]
        # face normal points along +axis; the quad separates plane i (lo) and i+1 (hi)
        lo = vol[tuple(slice(None, -1) if a == axis else slice(None) for a in range(3))]
        hi = vol[tuple(slice(1, None) if a == axis else slice(None) for a in range(3))]
        differs = lo != hi

        # move `axis` to the front so the remaining 2-D plane is (u, v)
        lo_p = np.moveaxis(lo, axis, 0)
        hi_p = np.moveaxis(hi, axis, 0)
        dif_p = np.moveaxis(differs, axis, 0)

        # label shown for a face: the non-zero side; if both non-zero, the smaller id
        # (deterministic and documented in docs/MESH3D.md)
        a = lo_p.astype(np.int64)
        b = hi_p.astype(np.int64)
        shown = np.where(a == 0, b, np.where(b == 0, a, np.minimum(a, b)))
        allowed = np.zeros(dif_p.shape, dtype=bool)
        for lab in keep:
            allowed |= (a == lab) | (b == lab)
        if include_outside:
            allowed |= dif_p & ((a == 0) | (b == 0))
        # a face is emitted only if the label it would show is kept
        allowed &= np.isin(shown, list(keep)) | ((a == 0) | (b == 0))
        mask = dif_p & allowed
        if not mask.any():
            continue

        key = np.where(mask, shown * 8 + axis, 0)   # any injective encoding per axis
        # keep the raw label for output
        for i_plane in range(key.shape[0]):
            k2 = key[i_plane]
            if not k2.any():
                continue
            starts, values = _runs(k2)
            for s, val in zip(starts, values):
                if val == 0:
                    continue
                row, col = divmod(int(s), k2.shape[1])
                # run length: up to the next run start or the end of this row
                run_len = 1
                while col + run_len < k2.shape[1] and k2[row, col + run_len] == val:
                    run_len += 1
                label = int(shown[i_plane, row, col])
                if label == 0:
                    culled += 1
                    continue
                if max_quads is not None and len(quad_list) >= max_quads:
                    continue
                # quad corners in grid coordinates: the face sits between planes
                base = [0, 0, 0]
                base[axis] = i_plane + 1
                p00 = list(base); p00[u_axis] = row;          p00[v_axis] = col
                p10 = list(base); p10[u_axis] = row + 1;      p10[v_axis] = col
                p11 = list(base); p11[u_axis] = row + 1;      p11[v_axis] = col + run_len
                p01 = list(base); p01[u_axis] = row;          p01[v_axis] = col + run_len
                quad_list.append((vertex(p00), vertex(p10), vertex(p11), vertex(p01)))
                lab_list.append(label)
                # bit 7 of the axis byte marks a face that touches label 0, i.e. the
                # outer surface of the annotated brain. Costs no extra bytes.
                outer = 1 if (int(a[i_plane, row, col]) == 0 or int(b[i_plane, row, col]) == 0) else 0
                rect_list.append((axis | (outer << 7), i_plane + 1, row, col, run_len))

    positions = np.asarray(pos_list, dtype=np.float32) * spacing_um
    if positions.size:
        centre = np.asarray(vol.shape, dtype=np.float32) * spacing_um / 2.0
        positions -= centre
    quads = np.asarray(quad_list, dtype=np.int32).reshape(-1, 4)
    labels = np.asarray(lab_list, dtype=np.int32)
    rects = np.asarray(rect_list, dtype=np.int32).reshape(-1, 5)

    stats = {
        "spacing_um": spacing_um,
        "grid_shape": list(vol.shape),
        "min_volume_mm3": min_volume_mm3,
        "n_labels_kept": len(keep),
        "n_labels_in_volume": int((ids > 0).sum()),
        "n_vertices": int(positions.shape[0]),
        "n_quads": int(quads.shape[0]),
        "n_triangles": int(quads.shape[0] * 2),
        "outside_faces_kept": bool(include_outside),
    }
    return SurfaceMesh(positions=positions, quads=quads, quad_labels=labels, rects=rects,
                       spacing_um=spacing_um, origin_um=(0.0, 0.0, 0.0), stats=stats)


def pack(mesh: SurfaceMesh, label_ids: list[int]) -> dict:
    """Compress the mesh for embedding in HTML.

    The faces come from a voxel grid and are axis-aligned, so there is no need to
    ship a vertex table at all: each quad is fully described by
    ``(axis, plane, u0, v0, run_length)`` in grid coordinates.  That is 10 bytes
    per quad before compression, versus 32 bytes for a shared vertex table plus
    uint32 indices, and the browser rebuilds the geometry when it decodes.

    Layout per quad (little endian, 10 bytes):
        axis : uint8            0 = AP, 1 = DV, 2 = ML (bits 0-1); bit 7 set when the
                                face touches label 0, i.e. it is part of the brain's
                                outer surface
        plane: uint16           grid index of the face along ``axis``
        u0   : uint16           first corner along the first in-plane axis
        v0   : uint16           first corner along the second in-plane axis
        len  : uint16           run length along the second in-plane axis
        label: uint16           index into ``label_ids``
    """
    lut = {lab: i for i, lab in enumerate(label_ids)}
    rects = mesh.rects
    qidx = np.array([lut.get(int(v), 0) for v in mesh.quad_labels], dtype=np.uint16)

    axis = rects[:, 0].astype(np.uint8)          # already carries the outer flag in bit 7
    plane = rects[:, 1].astype(np.uint16)
    u0 = rects[:, 2].astype(np.uint16)
    v0 = rects[:, 3].astype(np.uint16)
    run = rects[:, 4].astype(np.uint16)

    n = rects.shape[0]
    wide_label = len(label_ids) > 256
    stride = 11 if wide_label else 10
    buf = np.empty((n, stride), dtype=np.uint8)
    buf[:, 0] = axis
    buf[:, 1:3] = plane.view(np.uint8).reshape(n, 2)
    buf[:, 3:5] = u0.view(np.uint8).reshape(n, 2)
    buf[:, 5:7] = v0.view(np.uint8).reshape(n, 2)
    buf[:, 7:9] = run.view(np.uint8).reshape(n, 2)
    if wide_label:
        buf[:, 9:11] = qidx.view(np.uint8).reshape(n, 2)
    else:
        buf[:, 9] = np.clip(qidx, 0, 255).astype(np.uint8)

    raw = np.ascontiguousarray(buf).tobytes()
    payload_b64 = base64.b64encode(zlib.compress(raw, 9)).decode("ascii")

    stats = dict(mesh.stats)
    stats["n_faces_encoded"] = int(n)
    stats["bytes_per_face_uncompressed"] = stride
    return {
        "encoding": (f"axis-aligned rects, {stride} bytes/face: axis u8 | plane u16 | u0 u16 | "
                     f"v0 u16 | run u16 | label {'u16' if wide_label else 'u8'}"),
        "grid_shape": list(mesh.stats["grid_shape"]),
        "spacing_um": mesh.spacing_um,
        "label_width": 2 if wide_label else 1,
        "origin_um": [
            -mesh.stats["grid_shape"][0] * mesh.spacing_um / 2.0,
            -mesh.stats["grid_shape"][1] * mesh.spacing_um / 2.0,
            -mesh.stats["grid_shape"][2] * mesh.spacing_um / 2.0,
        ],
        "n_faces": int(n),
        "label_ids": label_ids,
        "faces_b64": payload_b64,
        "stats": stats,
        "bytes": {"faces": len(payload_b64), "total": len(payload_b64)},
    }
