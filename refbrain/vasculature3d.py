"""Region table, packed geometry and page assembly for the inferred vasculature."""
from __future__ import annotations

import base64
import json
import math
import time
import zlib
from pathlib import Path

import numpy as np

from . import vasculature_synth as vs

# Labels that must not host a tree: the outside of the brain and Allen's "root".
EXCLUDE_LABELS = {0, 997}


def region_table(index: np.ndarray, con, spacing_um: float, min_volume_mm3: float = 4.0,
                 limit: int = 40, exclude_ancestors: tuple = ()) -> list[dict]:
    """One entry per annotation label that actually owns voxels.

    The annotation is a partition, so structures picked from their own voxels
    cannot overlap each other -- unlike table volumes, which are aggregated and
    would give a parent and its child a tree in the same space.

    ``centroid_um`` is returned in micrometres of the same frame the voxel grid
    uses (index * spacing), not in CCF millimetres.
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
        sid, acr, name, _pid, colour = meta[lab]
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
        # the centroid of a thin or curved layer can fall outside the label, so
        # grow from the label voxel closest to it instead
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


def brain_outline(index: np.ndarray, spacing_um: float, origin_um,
                  max_points: int = 24000, seed: int = 7) -> dict:
    """Sparse point cloud of the brain surface, used only as a spatial reference."""
    solid = index > 0
    surf = np.zeros(solid.shape, dtype=bool)
    for axis in range(3):
        lo = np.take(solid, range(0, solid.shape[axis] - 1), axis=axis)
        hi = np.take(solid, range(1, solid.shape[axis]), axis=axis)
        edge = lo != hi
        sl = [slice(None)] * 3
        sl2 = [slice(None)] * 3
        sl[axis] = slice(0, -1)
        sl2[axis] = slice(1, None)
        surf[tuple(sl)] |= edge
        surf[tuple(sl2)] |= edge
    pts = np.argwhere(surf)
    if len(pts) > max_points:
        rng = np.random.default_rng(seed)
        pts = pts[np.sort(rng.choice(len(pts), size=max_points, replace=False))]
    xyz = np.ascontiguousarray(pts.astype(np.int16))
    return {
        "n_points": int(len(xyz)),
        "spacing_um": spacing_um,
        "origin_um": [float(x) for x in origin_um],
        "points_b64": base64.b64encode(zlib.compress(xyz.tobytes(), 9)).decode("ascii"),
    }


def _region_payload(tree) -> dict:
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


def region_points(regions: list[dict], spacing_um: float, origin_um) -> dict:
    """One anchor point per region, quantised like the vessels.

    Used by the viewer to answer "which regions does this section cut through"
    without needing the full annotation volume in the browser.
    """
    n = len(regions)
    arr = np.zeros((n, 4), dtype=np.int16)
    for i, r in enumerate(regions):
        anc = r.get("anchor_um") or r["centroid_um"]
        for k in range(3):
            arr[i, k] = int(round((anc[k] - origin_um[k]) / spacing_um))
        arr[i, 3] = int(r["allen_id"] % 4096)     # stable per-region tag
    raw = np.ascontiguousarray(arr, dtype="<i2").tobytes()
    return {
        "n_points": int(n),
        "spacing_um": spacing_um,
        "origin_um": [float(x) for x in origin_um],
        "points_b64": base64.b64encode(zlib.compress(raw, 9)).decode("ascii"),
        "order": [r["acronym"] for r in regions],
    }


def build(con, derived_dir, out_path, min_volume_mm3: float = 4.0, limit: int = 40,
          budget_vessels: int = 40000, spacing_um: float = 50.0) -> dict:
    derived_dir = Path(derived_dir)
    idx = np.load(derived_dir / f"label_index_{int(spacing_um)}um.npy")
    grid_shape = idx.shape
    # vessel and region coordinates are grid voxel indices; spacing carries the
    # conversion to micrometres, so the origin is zero.
    origin_um = (0.0, 0.0, 0.0)

    t0 = time.time()
    regions = region_table(idx, con, spacing_um=spacing_um,
                           min_volume_mm3=min_volume_mm3, limit=limit,
                           exclude_ancestors=("fiber tracts", "ventricular systems"))
    built = vs.build_all(regions, budget_vessels=budget_vessels, index=idx,
                         spacing_um=spacing_um)
    packed = pack_vessels(built["trees"], spacing_um, grid_shape, origin_um)

    provenance = {
        "measured": vs.MEASURED,
        "derived": vs.DERIVED,
        "assumed": {k: v for k, v in vs.ASSUMED.items() if k != "regional_cbf"},
        "assumed_regional_cbf": vs.ASSUMED["regional_cbf"],
        "status_legend": {
            "observed": "statistic of the one imaged vascular block in this project "
                        "(SSp block, 610x610x660 um)",
            "derived": "computed here from observed statistics plus a stated relation",
            "inferred": "topology and path produced by the documented growth rule",
            "assumed": "free parameter chosen for this build, not measured",
        },
        "not_a_measurement": (
            "This scaffold is not imaged vasculature. Whole-brain capillary geometry has not "
            "been measured in any animal. Every vessel here is inferred from a growth rule or "
            "assumed; none is observed. The measured block is kept separate and is the only "
            "imaged geometry in the project."),
        "not_connected": (
            "Trees are grown per region and are not joined to each other or to the great "
            "vessels: no public dataset gives whole-brain vascular connectivity, so no such "
            "edges are invented here."),
        "flow_model": (
            "Flow is not copied from published CBF. It is predicted from the geometry: each "
            "tree's series/parallel resistance is summed from eta(D)*L/(K*D^4) with "
            "Pries-Secomb viscosity, then driven by an assumed pressure gap. The coverage "
            "fraction is the ratio of that prediction to the regional CBF the tree ought to "
            "reproduce, so the model can be checked instead of restating its own input."),
    }

    body = {
        "vessels": packed,
        "outline": brain_outline(idx, spacing_um, origin_um),
        "region_points": region_points(regions, spacing_um, origin_um),
        "regions": [_region_payload(t) for t in built["trees"]],
        "provenance": provenance,
        "params": {
            "min_volume_mm3": min_volume_mm3, "budget_vessels": budget_vessels,
            "spacing_um": spacing_um, "n_regions": built["n_regions"],
            "volume_covered_mm3": built["volume_covered_mm3"],
            "total_brain_mm3": round(float((idx > 0).sum() * spacing_um ** 3 / 1e9), 3),
        },
    }

    template = Path(__file__).with_name("viewer_vessels.html").read_text(encoding="utf-8")
    html = template.replace("/*__DATA__*/",
                            json.dumps(body, ensure_ascii=False, separators=(",", ":")))
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8", newline="\n")

    cov = [t.coverage_fraction for t in built["trees"]]
    return {
        "out": str(out_path),
        "html_mb": round(out_path.stat().st_size / 1e6, 2),
        "n_regions": built["n_regions"],
        "n_vessels": built["n_vessels"],
        "payload_mb": round(packed["bytes"]["total"] / 1e6, 2),
        "volume_covered_mm3": built["volume_covered_mm3"],
        "coverage_median": round(float(np.median(cov)), 6) if cov else 0.0,
        "coverage_min": round(float(np.min(cov)), 6) if cov else 0.0,
        "coverage_max": round(float(np.max(cov)), 6) if cov else 0.0,
        "seconds": round(time.time() - t0, 1),
        "regions": [_region_payload(t) for t in built["trees"]],
    }
