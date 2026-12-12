"""Region selection and browser packing for the inferred vasculature layer.

This module holds the pieces the unified 3D page needs; the page itself is
assembled by refbrain/brain3d.py so the structure layer and the vessel layer
share one camera, one section plane and one picking pass.
"""
from __future__ import annotations

import base64
import math
import zlib

import numpy as np

# Labels that must not host a tree: the outside of the brain and Allen's "root".
EXCLUDE_LABELS = {0, 997}


def region_table(index: np.ndarray, con, spacing_um: float, min_volume_mm3: float = 4.0,
                 limit: int = 40, exclude_ancestors: tuple = ()) -> list[dict]:
    """One entry per annotation label that actually owns voxels.

    The annotation is a partition, so structures picked from their own voxels
    cannot overlap each other -- unlike table volumes, which are aggregated and
    would give a parent and its child a tree in the same space.

    ``centroid_um`` and ``anchor_um`` are in micrometres of the same frame the
    voxel grid uses (index * spacing), not in CCF millimetres.  ``anchor_um`` is
    the label voxel nearest the centroid: for a thin or C-shaped structure the
    centroid can lie outside the label, and a tree grown from there would start
    outside its own region.
    """
    voxel_um3 = spacing_um ** 3
    meta = {}
    for r in con.execute("SELECT allen_id, acronym, name, parent_id, structure_id, "
                         "color_hex FROM structures"):
        meta[int(r["allen_id"])] = (r["structure_id"], r["acronym"], r["name"],
                                    r["parent_id"], r["color_hex"])
    sid_to_aid = {v[0]: k for k, v in meta.items()}

    labels, counts = np.unique(index, return_counts=True)
    rows = []
    for lab, n in zip(labels.tolist(), counts.tolist()):
        if lab in EXCLUDE_LABELS or lab not in meta:
            continue
        vol_mm3 = n * voxel_um3 / 1e9
        if vol_mm3 < min_volume_mm3:
            continue
        rows.append((vol_mm3, lab))
    rows.sort(reverse=True)

    picked = []
    for vol_mm3, lab in rows:
        if len(picked) >= limit:
            break
        _sid, acr, name, _pid, colour = meta[lab]
        parents = []
        cur_sid = meta[lab][3]
        seen = set()
        while cur_sid and cur_sid not in seen:
            seen.add(cur_sid)
            aid = sid_to_aid.get(cur_sid)
            if aid is None:
                break
            parents.append(meta[aid][1])
            cur_sid = meta[aid][3]
        if exclude_ancestors and any(p in exclude_ancestors for p in parents):
            continue
        mask = index == lab
        pts = np.argwhere(mask)
        cen = pts.mean(axis=0)
        d2 = ((pts - cen) ** 2).sum(axis=1)
        anchor = pts[int(np.argmin(d2))]
        picked.append({
            "region_id": f"RB:STR:CCF2017:{lab}",
            "allen_id": int(lab),
            "acronym": acr,
            "name": name,
            "color": colour,
            "volume_mm3": round(vol_mm3, 4),
            "n_voxels": int(mask.sum()),
            "centroid_um": tuple(float(x) * spacing_um for x in cen),
            "anchor_um": tuple(float(x) * spacing_um for x in anchor),
            "bbox_voxels": (tuple(int(x) for x in pts.min(axis=0)),
                            tuple(int(x) for x in pts.max(axis=0))),
            "radius_um": (3.0 * vol_mm3 * 1e9 / (4.0 * math.pi)) ** (1.0 / 3.0),
            "seed": int(lab) * 7919 + 13,
            "ancestors": parents,
        })
    return picked


def pack_vessels(trees, spacing_um: float, grid_shape, origin_um) -> dict:
    """Quantise vessel endpoints to an int16 grid and compress with zlib."""
    order = []
    for tree_i, tree in enumerate(trees):
        for v in tree.vessels:
            order.append((tree_i, v))
    n = len(order)
    xyz = np.zeros((n, 6), dtype=np.int16)
    ktg = np.zeros((n, 3), dtype=np.uint16)
    diam = np.zeros(n, dtype=np.float32)
    flow = np.zeros(n, dtype=np.float32)
    for i, (ti, v) in enumerate(order):
        a, b = v.a, v.b
        for k in range(3):
            xyz[i, k] = int(round((a[k] - origin_um[k]) / spacing_um))
            xyz[i, 3 + k] = int(round((b[k] - origin_um[k]) / spacing_um))
        diam[i] = v.diameter_um
        flow[i] = v.flow_nl_min
        ktg[i] = (0 if v.tree == "artery" else 1, ti, min(v.generation, 65535))

    dq = np.clip(np.round(diam * 10.0), 1, 65535).astype(np.uint16)
    # signed log quantisation: 0.001 nl/min resolution near zero, ~0.02 % relative
    # resolution at 1e4 nl/min, fit into int16
    fq = np.clip(np.round(np.sign(flow) * np.log10(1.0 + np.abs(flow) * 1000.0) * 200.0),
                 -32000, 32000).astype(np.int16)

    def b64(a):
        raw = np.ascontiguousarray(a, dtype=a.dtype.newbyteorder("<")).tobytes()
        return base64.b64encode(zlib.compress(raw, 9)).decode("ascii")

    payload = {
        "n_vessels": int(n),
        "spacing_um": spacing_um,
        "origin_um": [float(x) for x in origin_um],
        "grid_shape": [int(x) for x in grid_shape],
        "diameter_scale": 10.0,
        "flow_encoding": "sign(v)*log10(1+|v|*1000)*200, v in nl/min at the segment",
        "xyz_b64": b64(xyz),
        "kind_tree_gen_b64": b64(ktg),
        "diameter_b64": b64(dq),
        "flow_b64": b64(fq),
    }
    payload["bytes"] = {
        "total": sum(len(payload[k]) for k in
                     ("xyz_b64", "kind_tree_gen_b64", "diameter_b64", "flow_b64")),
    }
    return payload


def region_payload(tree) -> dict:
    """JSON-safe per-region record for the viewer panel."""
    art = tree.arterial
    return {
        "region_id": tree.region_id,
        "acronym": tree.acronym,
        "volume_mm3": round(tree.volume_mm3, 3),
        "cbf_ml_g_min": tree.cbf_ml_g_min,
        "cbf_group": tree.notes.get("cbf_group", "default"),
        "radial_flow_nl_min": round(tree.radial_flow_nl_min, 3),
        "tree_flow_nl_min": round(tree.tree_flow_nl_min, 4),
        "coverage_fraction": tree.coverage_fraction,
        "inlet_diameter_um": round(tree.inlet_diameter_um, 2),
        "outlet_diameter_um": round(tree.venous_outlet_diameter_um, 2),
        "n_leaf": tree.n_leaf,
        "n_real_paths": round(tree.n_real_paths, 1),
        "n_vessels": len(tree.vessels),
        "total_length_um": round(tree.total_length_um, 1),
        "leaf_velocity_mm_s": round(art[-1].velocity_mm_s if art else 0.0, 4),
        "capillary_velocity_mm_s": tree.capillary_velocity_mm_s,
        "max_reynolds": round(max((v.reynolds for v in art), default=0.0), 4),
        "notes": tree.notes,
    }
