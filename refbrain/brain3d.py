"""Assemble the interactive 3D structural page (docs/brain3d.html).

Pipeline
--------
1. load the 50 um label index (produced by scripts/build_reference.py),
2. extract merged label-boundary faces (refbrain/mesh3d.py),
3. attach per-structure metadata: colour, volume, coverage, hierarchy,
4. wrap it in refbrain/viewer_3d.html with the data inlined.

Nothing here invents geometry: every face comes from the Allen CCF annotation
volume.  What the CCF does not say is written as `not_covered` in the coverage
table, and the page shows it.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from . import mesh3d, store

INDEX_50UM = "label_index_50um.npy"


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
            "color": mesh3d_hex_to_rgb(r["color_hex"]),
            "volume_mm3": round((r["volume_um3"] or 0) / 1e9, 4),
            "parent_acronym": parent["acronym"] if parent else None,
            "n_children": n_children.get(r["structure_id"], 0),
            "cov": cov.get(aid, {}),
        }
    return out


def mesh3d_hex_to_rgb(hex_str: str) -> list[int]:
    h = (hex_str or "FFFFFF").lstrip("#")
    if len(h) != 6:
        h = "FFFFFF"
    return [int(h[i:i + 2], 16) for i in (0, 2, 4)]


def build_tree(con, kept_ids: set[int], labels: dict) -> list[dict]:
    """Hierarchy pruned to what the mesh can actually show."""
    rows = [dict(r) for r in con.execute(
        "SELECT allen_id, parent_id, graph_order, acronym FROM structures ORDER BY graph_order")]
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
        return {"id": aid, "ch": [node(c) for c in sorted(children.get(aid, []))]}

    roots = [aid for aid in keep if by_sid.get(parent_of.get(aid)) not in keep]
    return [node(r) for r in sorted(roots)]


def build(con, derived_dir, out_path, spacing_um: float = 50.0,
          min_volume_mm3: float = 1.0) -> dict:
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

    # per-label bounding box in grid coordinates (used by the tree "focus" action)
    bboxes = {}
    flat = volume.ravel()
    order = np.argsort(flat, kind="stable")
    sorted_vals = flat[order]
    uniq, starts = np.unique(sorted_vals, return_index=True)
    ends = np.append(starts[1:], flat.size)
    shape = volume.shape
    for lab, s, e in zip(uniq, starts, ends):
        lab = int(lab)
        if lab not in kept:
            continue
        sel = order[s:e]
        ap, rest = np.divmod(sel, shape[1] * shape[2])
        dv, ml = np.divmod(rest, shape[2])
        bboxes[str(lab)] = [int(ap.min()), int(dv.min()), int(ml.min()),
                            int(ap.max()), int(dv.max()), int(ml.max())]

    note = (
        f"几何来自 Allen CCF 2017 标注体（10 µm 原始体素，此处按 {spacing_um:.0f} µm 重采样以控制体积）。"
        f"体积 ≥ {min_volume_mm3} mm³ 的结构有完整内部边界（{mesh.stats['n_labels_kept']} 个）；"
        f"更小的结构只在接触脑表面处现身（因此共 {len(kept)} 个可点选），其内部边界在 "
        f"{spacing_um:.0f} µm 网格上不足以稳定成形，存在性由结构树与成分表体现。"
        "点击面得到的是<strong>图谱归属</strong>，不是该个体的实测边界。"
        "血管、细胞、液体区室的状态见右侧覆盖表——缺失一律标 <code>not_covered</code>，不是 0。"
    )

    data = {
        "mesh": packed,
        "labels": labels,
        "tree": tree,
        "bboxes": bboxes,
        "note": note,
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
    }

    template = Path(__file__).with_name("viewer_3d.html").read_text(encoding="utf-8")
    payload = json.dumps(data, ensure_ascii=False, separators=(",", ":"))
    html = template.replace("/*__DATA__*/", payload).replace("__TITLE__", "mouse CCF 2017")
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8", newline="\n")

    return {
        "out": str(out_path),
        "html_mb": round(out_path.stat().st_size / 1e6, 2),
        "mesh_mb": round(packed["bytes"]["total"] / 1e6, 2),
        "n_faces": packed["n_faces"],
        "n_labels": len(kept),
        "n_tree_nodes": sum(1 for _ in labels),
        "spacing_um": spacing_um,
        "min_volume_mm3": min_volume_mm3,
        "seconds": round(time.time() - t0, 1),
        "stats": packed["stats"],
    }
