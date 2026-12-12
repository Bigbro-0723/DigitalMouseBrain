"""Assemble the single interactive 3D page: structure + inferred vasculature.

Pipeline
--------
1. load the 50 um label index (written by scripts/build_reference.py),
2. extract merged label-boundary faces (refbrain/mesh3d.py),
3. grow the inferred vessel scaffold inside each region's own mask
   (refbrain/vasculature_synth.py) and pack it for the browser,
4. attach per-structure metadata: colour, volume, coverage, hierarchy,
5. wrap all of it in refbrain/viewer_brain.html with the data inlined.

Nothing here invents geometry that claims to be measured: every structure face
comes from the Allen CCF annotation volume, and every vessel is tagged inferred
or assumed.  What the CCF does not say is written as `not_covered`, and the page
shows it.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from . import mesh3d, vasculature3d as v3, vasculature_synth as vs

INDEX_50UM = "label_index_50um.npy"


def hex_to_rgb(hex_str: str) -> list[int]:
    h = (hex_str or "FFFFFF").lstrip("#")
    if len(h) != 6:
        h = "FFFFFF"
    return [int(h[i:i + 2], 16) for i in (0, 2, 4)]


def build_labels(con, kept_ids: set[int]) -> dict:
    """Metadata for every structure that has faces on the mesh."""
    cov = {}
    for r in con.execute(
            "SELECT s.allen_id, c.modality, c.status FROM coverage c "
            "JOIN structures s ON s.structure_id = c.structure_id"):
        cov.setdefault(int(r["allen_id"]), {})[r["modality"]] = r["status"]

    rows = [dict(r) for r in con.execute(
        "SELECT structure_id, allen_id, acronym, name, color_hex, volume_um3, parent_id, graph_order "
        "FROM structures ORDER BY graph_order")]
    by_sid = {r["structure_id"]: r for r in rows}
    n_children = {}
    for r in rows:
        if r["parent_id"]:
            n_children[r["parent_id"]] = n_children.get(r["parent_id"], 0) + 1

    out = {}
    for r in rows:
        aid = int(r["allen_id"])
        if aid not in kept_ids:
            continue
        parent = by_sid.get(r["parent_id"]) if r["parent_id"] else None
        out[str(aid)] = {
            "acronym": r["acronym"],
            "name": r["name"],
            "color": hex_to_rgb(r["color_hex"]),
            "volume_mm3": round((r["volume_um3"] or 0) / 1e9, 4),
            "parent_acronym": parent["acronym"] if parent else None,
            "n_children": n_children.get(r["structure_id"], 0),
            "cov": cov.get(aid, {}),
        }
    return out


def build_tree(con, kept_ids: set[int], labels: dict) -> list[dict]:
    """Hierarchy pruned to what the mesh can actually show."""
    rows = [dict(r) for r in con.execute(
        "SELECT allen_id, parent_id, graph_order, acronym FROM structures ORDER BY graph_order")]
    acr_of = {int(r["allen_id"]): r["acronym"] for r in rows}
    keep = set(kept_ids)
    # a parent survives if any descendant is on the mesh
    parent_of = {int(r["allen_id"]): r["parent_id"] for r in rows}
    by_sid = {r["structure_id"]: int(r["allen_id"]) for r in
              con.execute("SELECT structure_id, allen_id FROM structures")}

    def ancestors(aid):
        cur = parent_of.get(aid)
        while cur:
            yield by_sid[cur]
            cur = parent_of.get(by_sid[cur])

    for aid in list(kept_ids):
        keep.update(ancestors(aid))

    children = {}
    for aid in keep:
        pid = parent_of.get(aid)
        pa = by_sid.get(pid) if pid else None
        if pa is not None and pa in keep:
            children.setdefault(pa, []).append(aid)

    def node(aid):
        return {"id": aid, "acr": acr_of.get(aid, str(aid)),
                "ch": [node(c) for c in sorted(children.get(aid, []))]}

    roots = [aid for aid in keep if by_sid.get(parent_of.get(aid)) not in keep]
    return [node(r) for r in sorted(roots)]


def label_bboxes(volume: np.ndarray, keep: set[int]) -> dict:
    """Per-label bounding box in grid coordinates, for the section readout."""
    flat = volume.ravel()
    order = np.argsort(flat, kind="stable")
    uniq, starts = np.unique(flat[order], return_index=True)
    ends = np.append(starts[1:], flat.size)
    shape = volume.shape
    out = {}
    for lab, s, e in zip(uniq, starts, ends):
        lab = int(lab)
        if lab not in keep:
            continue
        sel = order[s:e]
        ap, rest = np.divmod(sel, shape[1] * shape[2])
        dv, ml = np.divmod(rest, shape[2])
        out[str(lab)] = [int(ap.min()), int(dv.min()), int(ml.min()),
                         int(ap.max()), int(dv.max()), int(ml.max())]
    return out


def vessel_payload(con, volume: np.ndarray, spacing_um: float,
                   min_region_mm3: float, region_limit: int,
                   budget_vessels: int) -> tuple[dict, dict, list, dict]:
    """Region table -> mask-aware trees -> packed geometry in the mesh frame."""
    regions = v3.region_table(volume, con, spacing_um=spacing_um,
                             min_volume_mm3=min_region_mm3, limit=region_limit,
                             exclude_ancestors=("fiber tracts", "ventricular systems"))
    built = vs.build_all(regions, budget_vessels=budget_vessels, index=volume,
                         spacing_um=spacing_um)
    shape = volume.shape
    packed = v3.pack_vessels(built["trees"], spacing_um, shape, (0.0, 0.0, 0.0))
    # the mesh lives in a volume-centred frame; move the vessels into the same one
    packed["origin_um"] = [-(shape[k] * spacing_um / 2.0) for k in range(3)]
    payload = [v3.region_payload(t) for t in built["trees"]]
    summary = {
        "n_regions": built["n_regions"],
        "n_vessels": built["n_vessels"],
        "volume_covered_mm3": built["volume_covered_mm3"],
        "total_brain_mm3": round(float((volume > 0).sum() * spacing_um ** 3 / 1e9), 3),
        "mask_aware": True,
    }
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
            "The vessel layer is not imaged vasculature. Whole-brain capillary geometry has "
            "not been measured in any animal. Every vessel here is inferred from a growth "
            "rule or assumed; none is observed. The measured SSp block stays separate and is "
            "the only imaged vascular geometry in the project."),
        "not_connected": (
            "Trees are grown per region and are not joined to each other or to the great "
            "vessels: no public dataset gives whole-brain vascular connectivity, so no such "
            "edges are invented here."),
        "flow_model": (
            "Flow is not copied from published CBF. It is predicted from the geometry: each "
            "tree's series/parallel resistance is summed from eta(D)*L/(K*D^4) with "
            "Pries-Secomb viscosity, then driven by an assumed pressure gap. The coverage "
            "fraction is the ratio of that prediction to the regional CBF the tree ought to "
            "reproduce."),
    }
    return packed, provenance, payload, summary


def build(con, derived_dir, out_path, spacing_um: float = 50.0,
          min_volume_mm3: float = 1.0, with_vessels: bool = True,
          min_region_mm3: float = 1.0, region_limit: int = 120,
          budget_vessels: int = 60000) -> dict:
    derived_dir = Path(derived_dir)
    idx_path = derived_dir / INDEX_50UM
    if not idx_path.exists():
        raise FileNotFoundError(
            f"missing {idx_path}; run scripts/build_reference.py first (it writes the 50 um index)")

    t0 = time.time()
    volume = np.load(idx_path)
    mesh = mesh3d.build_surface(volume.astype(np.int32), spacing_um=spacing_um,
                                min_volume_mm3=min_volume_mm3)

    kept = sorted({int(v) for v in mesh.quad_labels if int(v) > 0})
    packed = mesh3d.pack(mesh, kept)

    labels = build_labels(con, set(kept))
    tree = build_tree(con, set(kept), labels)
    bboxes = label_bboxes(volume, set(kept))

    vessels = provenance = None
    region_payload = []
    vsummary = None
    if with_vessels:
        vessels, provenance, region_payload, vsummary = vessel_payload(
            con, volume, spacing_um, min_region_mm3, region_limit, budget_vessels)

    region_count = vsummary["n_regions"] if vsummary else 0
    note = (
        f"<strong>结构层</strong>来自 Allen CCF 2017 标注体（10 µm 原始体素，此处按 {spacing_um:.0f} µm "
        f"重采样以控制体积）。体积 ≥ {min_volume_mm3} mm³ 的结构有完整内部边界"
        f"（{mesh.stats['n_labels_kept']} 个）；更小的结构只在接触脑表面处现身"
        f"（因此共 {len(kept)} 个可点选），其内部边界在 {spacing_um:.0f} µm 网格上不足以稳定成形，"
        "存在性由结构树与成分表体现。点击结构面得到的是<strong>图谱归属</strong>，不是该个体的实测边界。"
    )
    if vsummary:
        note += (
            f"<br><strong>血管层是推断的</strong>：{region_count} 个脑区各自在自身标注掩膜内按穆雷定律生长，"
            f"共 {vsummary['n_vessels']:,} 段，覆盖 {vsummary['volume_covered_mm3']} / "
            f"{vsummary['total_brain_mm3']} mm³；各树之间没有连通（没有公开数据给出全脑血管连通拓扑）。"
            "缺失一律标 <code>not_covered</code>，不是 0。")

    data = {
        "mesh": packed,
        "labels": labels,
        "tree": tree,
        "bboxes": bboxes,
        "vessels": vessels,
        "regions": region_payload,
        "vessel_provenance": provenance,
        "params": vsummary or {"n_regions": 0, "n_vessels": 0,
                               "volume_covered_mm3": 0, "total_brain_mm3": 0},
        "note": note,
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
    }

    template = Path(__file__).with_name("viewer_brain.html").read_text(encoding="utf-8")
    payload = json.dumps(data, ensure_ascii=False, separators=(",", ":"))
    html = template.replace("/*__DATA__*/", payload)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8", newline="\n")

    return {
        "out": str(out_path),
        "html_mb": round(out_path.stat().st_size / 1e6, 2),
        "mesh_mb": round(packed["bytes"]["total"] / 1e6, 2),
        "n_faces": packed["n_faces"],
        "n_labels": len(kept),
        "n_regions": region_count,
        "n_vessels": vsummary["n_vessels"] if vsummary else 0,
        "vessel_payload_mb": round(vessels["bytes"]["total"] / 1e6, 3) if vessels else 0.0,
        "volume_covered_mm3": vsummary["volume_covered_mm3"] if vsummary else 0.0,
        "spacing_um": spacing_um,
        "min_volume_mm3": min_volume_mm3,
        "seconds": round(time.time() - t0, 1),
        "stats": packed["stats"],
    }
