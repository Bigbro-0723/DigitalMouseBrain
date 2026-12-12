"""SQLite store: the queryable reference brain produced by the build step."""
from __future__ import annotations

import json
import sqlite3
from pathlib import Path

import numpy as np

SCHEMA = """
CREATE TABLE datasets (
  dataset_id TEXT PRIMARY KEY, name TEXT, version TEXT, url TEXT,
  license TEXT, license_url TEXT, species TEXT, bytes INTEGER, sha256 TEXT,
  retrieved_at TEXT, note TEXT
);
CREATE TABLE structures (
  structure_id TEXT PRIMARY KEY, allen_id INTEGER UNIQUE, acronym TEXT, name TEXT,
  parent_id TEXT, st_level INTEGER, graph_order INTEGER, has_voxels INTEGER,
  volume_um3 REAL, centroid_ap_um REAL, centroid_dv_um REAL, centroid_ml_um REAL,
  color_hex TEXT
);
CREATE TABLE networks (
  network_id TEXT PRIMARY KEY, name TEXT, source TEXT, species TEXT,
  n_nodes INTEGER, n_segments INTEGER, box_x_um REAL, box_y_um REAL, box_z_um REAL,
  total_length_um REAL, registration_status TEXT, attached_structure_id TEXT
);
CREATE TABLE vessel_nodes (
  node_id TEXT PRIMARY KEY, network_id TEXT, node_key INTEGER,
  x_um REAL, y_um REAL, z_um REAL, degree INTEGER, is_terminal INTEGER
);
CREATE TABLE vessels (
  segment_id TEXT PRIMARY KEY, network_id TEXT, seg_key INTEGER, type_code INTEGER,
  node_a TEXT, node_b TEXT, diameter_um REAL, radius_um REAL, length_um REAL,
  mid_x_um REAL, mid_y_um REAL, mid_z_um REAL,
  surface_area_um2 REAL, volume_um3 REAL
);
CREATE TABLE evidence (
  evidence_id TEXT PRIMARY KEY, entity_id TEXT, entity_kind TEXT, source_name TEXT,
  source_version TEXT, source_url TEXT, license TEXT, species TEXT, status TEXT,
  units TEXT, spatial_scale TEXT, method TEXT, specimen TEXT,
  upstream TEXT, note TEXT, retrieved_at TEXT
);
CREATE TABLE projections (
  projection_id TEXT PRIMARY KEY, dataset_id TEXT, injection_structure_id TEXT,
  target_structure_id TEXT, projection_density REAL, projection_volume REAL,
  normalized_projection_volume REAL, evidence_id TEXT
);
CREATE TABLE coverage (
  structure_id TEXT, modality TEXT, status TEXT, detail TEXT,
  PRIMARY KEY (structure_id, modality)
);
CREATE TABLE registration (
  network_id TEXT PRIMARY KEY, kind TEXT, transform TEXT, note TEXT
);
CREATE TABLE flow_runs (
  run_id TEXT PRIMARY KEY, network_id TEXT, bc_set TEXT, title TEXT,
  solver TEXT, model TEXT, units TEXT, hematocrit REAL,
  n_nodes INTEGER, n_segments INTEGER, n_inlets INTEGER, n_outlets INTEGER,
  inlet_pressure_mmhg REAL, outlet_pressure_surface_mmhg REAL,
  outlet_pressure_deep_mmhg REAL, crop_depth_um REAL,
  max_residual_nl_min REAL, max_residual_over_mean_flow REAL,
  total_inflow_nl_min REAL, wall_s REAL, created_at TEXT, notes TEXT
);
CREATE TABLE flow_results (
  run_id TEXT, segment_id TEXT, flow_nl_min REAL, direction INTEGER,
  velocity_mm_s REAL, pressure_drop_mmhg REAL, viscosity_cp REAL,
  reynolds REAL, status TEXT,
  PRIMARY KEY (run_id, segment_id)
);
CREATE TABLE flow_boundaries (
  run_id TEXT, node_id TEXT, pressure_mmhg REAL, kind TEXT, label TEXT,
  PRIMARY KEY (run_id, node_id)
);
CREATE INDEX idx_flow_results_segment ON flow_results(segment_id);
CREATE INDEX idx_structures_acronym ON structures(acronym);
CREATE INDEX idx_vessels_node_a ON vessels(node_a);
CREATE INDEX idx_vessels_node_b ON vessels(node_b);
CREATE INDEX idx_evidence_entity ON evidence(entity_id);
CREATE INDEX idx_proj_target ON projections(target_structure_id);
CREATE INDEX idx_proj_injection ON projections(injection_structure_id);
"""

MODALITIES = ("anatomy", "cells", "projections", "vasculature", "fluid")


def connect(path) -> sqlite3.Connection:
    con = sqlite3.connect(str(path))
    con.row_factory = sqlite3.Row
    return con


def create(path):
    path = Path(path)
    if path.exists():
        path.unlink()
    con = connect(path)
    con.executescript(SCHEMA)
    con.commit()
    return con


def insert_many(con, table, rows):
    if not rows:
        return
    if table == "evidence":
        rows = [{("evidence_id" if k == "id" else k): v for k, v in r.items()} for r in rows]
    cols = list(rows[0].keys())
    sql = f"INSERT INTO {table} ({','.join(cols)}) VALUES ({','.join('?' * len(cols))})"
    con.executemany(sql, [tuple(r[c] for c in cols) for r in rows])


def label_index_path(derived_dir) -> Path:
    return Path(derived_dir) / "label_index_100um.npy"


def save_label_index(derived_dir, array: np.ndarray):
    np.save(label_index_path(derived_dir), array)


def load_label_index(derived_dir) -> np.ndarray:
    return np.load(label_index_path(derived_dir))


def structures_lookup(con) -> dict:
    return {int(r["allen_id"]): dict(r) for r in con.execute("SELECT * FROM structures")}


def ancestors(con, structure_id: str) -> list[dict]:
    out, cur = [], structure_id
    by_id = {r["structure_id"]: dict(r) for r in con.execute("SELECT * FROM structures")}
    while cur and cur in by_id:
        out.append(by_id[cur])
        cur = by_id[cur]["parent_id"]
    return out


def region_at(con, derived_dir, ap_um: float, dv_um: float, ml_um: float, resolution_um: float = 100.0) -> dict:
    index = load_label_index(derived_dir)
    spacing = resolution_um
    i, j, k = int(ap_um // spacing), int(dv_um // spacing), int(ml_um // spacing)
    if not (0 <= i < index.shape[0] and 0 <= j < index.shape[1] and 0 <= k < index.shape[2]):
        raise ValueError("coordinate outside the CCF annotation volume")
    allen_id = int(index[i, j, k])
    if allen_id == 0:
        return {"allen_id": 0, "structure": None,
                "ancestors": [], "resolution_um": spacing,
                "note": "voxel is outside the annotated brain (CCF label 0)"}
    row = con.execute("SELECT * FROM structures WHERE allen_id=?", (allen_id,)).fetchone()
    if row is None:
        raise KeyError(f"label {allen_id} missing from structure table")
    return {
        "allen_id": allen_id,
        "structure": dict(row),
        "ancestors": ancestors(con, row["structure_id"])[1:],
        "resolution_um": spacing,
        "voxel_index": [i, j, k],
    }


def region_profile(con, key) -> dict:
    if isinstance(key, int) or str(key).isdigit():
        row = con.execute("SELECT * FROM structures WHERE allen_id=?", (int(key),)).fetchone()
    else:
        row = con.execute("SELECT * FROM structures WHERE acronym=?", (str(key),)).fetchone()
    if row is None:
        raise KeyError(f"unknown structure: {key}")
    structure = dict(row)
    children = [dict(r) for r in con.execute(
        "SELECT structure_id, acronym, name, volume_um3 FROM structures WHERE parent_id=? ORDER BY graph_order",
        (structure["structure_id"],))]
    coverage = {r["modality"]: {"status": r["status"], "detail": r["detail"]}
                for r in con.execute("SELECT * FROM coverage WHERE structure_id=?", (structure["structure_id"],))}
    evidence = [dict(r) for r in con.execute(
        "SELECT * FROM evidence WHERE entity_id=? ORDER BY status", (structure["structure_id"],))]
    networks = [dict(r) for r in con.execute(
        "SELECT network_id, registration_status, attached_structure_id, n_segments FROM networks WHERE attached_structure_id=?",
        (structure["structure_id"],))]
    return {"structure": structure, "children": children, "coverage": coverage,
            "evidence": evidence, "networks": networks}


def projections_from(con, key, limit: int = 15, leaf_only: bool = False) -> list[dict]:
    row = con.execute("SELECT structure_id, acronym FROM structures WHERE acronym=? OR structure_id=? OR allen_id=?", (key, key, int(key) if str(key).isdigit() else -1)).fetchone()
    if row is None:
        raise KeyError(f"unknown structure: {key}")
    sid = row["structure_id"]
    q = """
    SELECT AVG(p.projection_density) AS projection_density,
           AVG(p.projection_volume) AS projection_volume,
           AVG(p.normalized_projection_volume) AS normalized_projection_volume,
           COUNT(DISTINCT p.dataset_id) AS n_datasets,
           MIN(p.evidence_id) AS evidence_id,
           s.acronym, s.name, s.structure_id, s.volume_um3, s.has_voxels
    FROM projections p JOIN structures s ON s.structure_id = p.target_structure_id
    WHERE p.injection_structure_id = ?
    GROUP BY p.target_structure_id
    ORDER BY projection_density DESC LIMIT ?"""
    rows = [dict(r) for r in con.execute(q, (sid, limit if not leaf_only else 5000))]
    if leaf_only:
        rows = [r for r in rows if r["has_voxels"]]
    return rows[:limit]


def coverage_report(con, key=None) -> list[dict]:
    if key is None:
        q = ("SELECT s.acronym, s.name, c.modality, c.status, c.detail FROM coverage c "
             "JOIN structures s ON s.structure_id=c.structure_id ORDER BY s.graph_order, c.modality")
        return [dict(r) for r in con.execute(q)]
    row = con.execute("SELECT structure_id, acronym FROM structures WHERE acronym=?", (str(key),)).fetchone()
    if row is None:
        raise KeyError(f"unknown structure: {key}")
    q = ("SELECT modality, status, detail FROM coverage WHERE structure_id=? ORDER BY modality")
    return [dict(r) for r in con.execute(q, (row["structure_id"],))]


def vessel_detail(con, segment_id: str) -> dict:
    seg = con.execute("SELECT * FROM vessels WHERE segment_id=?", (segment_id,)).fetchone()
    if seg is None:
        raise KeyError(f"unknown segment: {segment_id}")
    seg = dict(seg)
    nodes = []
    for side in ("a", "b"):
        n = con.execute("SELECT * FROM vessel_nodes WHERE node_id=?", (seg[f"node_{side}"],)).fetchone()
        nodes.append(dict(n))
    adj = []
    for n in nodes:
        for r in con.execute("SELECT segment_id, diameter_um, length_um FROM vessels WHERE (node_a=? OR node_b=?) AND segment_id!=?",
                             (n["node_id"], n["node_id"], segment_id)):
            adj.append({"segment_id": r["segment_id"], "diameter_um": r["diameter_um"], "length_um": r["length_um"],
                        "via_node": n["node_id"]})
    evidence = [dict(r) for r in con.execute("SELECT * FROM evidence WHERE entity_id=?", (segment_id,))]
    registration = con.execute("SELECT * FROM registration WHERE network_id=?", (seg["network_id"],)).fetchone()
    return {"segment": seg, "nodes": nodes, "adjacent_segments": adj, "evidence": evidence,
            "registration": dict(registration) if registration else None}


def vessel_network_for(con, structure_id: str) -> dict | None:
    row = con.execute("SELECT * FROM networks WHERE attached_structure_id=?", (structure_id,)).fetchone()
    return dict(row) if row else None


def flow_runs(con) -> list[dict]:
    return [dict(r) for r in con.execute("SELECT * FROM flow_runs ORDER BY run_id")]


def flow_run(con, run_id: str) -> dict | None:
    row = con.execute("SELECT * FROM flow_runs WHERE run_id=?", (run_id,)).fetchone()
    if row is None:
        return None
    out = dict(row)
    out["boundaries"] = [dict(r) for r in con.execute(
        "SELECT * FROM flow_boundaries WHERE run_id=? ORDER BY node_id", (run_id,))]
    return out


def flow_for_segment(con, segment_id: str) -> list[dict]:
    q = ("SELECT f.*, r.bc_set, r.title, r.inlet_pressure_mmhg, r.outlet_pressure_surface_mmhg, "
         "r.outlet_pressure_deep_mmhg, r.hematocrit, r.model "
         "FROM flow_results f JOIN flow_runs r ON r.run_id=f.run_id "
         "WHERE f.segment_id=? ORDER BY f.run_id")
    return [dict(r) for r in con.execute(q, (segment_id,))]


def flow_map(con, run_id: str) -> dict[str, float]:
    return {r["segment_id"]: r["flow_nl_min"]
            for r in con.execute("SELECT segment_id, flow_nl_min FROM flow_results WHERE run_id=?", (run_id,))}


def vessel_geometry(con, network_id: str, limit: int | None = None) -> dict:
    """Compact geometry payload for rendering: node coords + segment endpoints/radii."""
    nodes = {r["node_id"]: (r["x_um"], r["y_um"], r["z_um"])
             for r in con.execute("SELECT node_id, x_um, y_um, z_um FROM vessel_nodes WHERE network_id=?", (network_id,))}
    q = "SELECT segment_id, node_a, node_b, diameter_um, length_um FROM vessels WHERE network_id=? ORDER BY seg_key"
    if limit:
        q += f" LIMIT {int(limit)}"
    segs = []
    for r in con.execute(q, (network_id,)):
        a, b = nodes[r["node_a"]], nodes[r["node_b"]]
        segs.append({"id": r["segment_id"], "a": a, "b": b,
                     "d": r["diameter_um"], "l": r["length_um"]})
    bbox = {
        "x": [min(v[0] for v in nodes.values()), max(v[0] for v in nodes.values())],
        "y": [min(v[1] for v in nodes.values()), max(v[1] for v in nodes.values())],
        "z": [min(v[2] for v in nodes.values()), max(v[2] for v in nodes.values())],
    }
    return {"nodes": len(nodes), "segments": segs, "bbox_um": bbox}


def missing_fields(con, structure_id: str) -> list[dict]:
    """Explicit data gaps: which modality is missing and what it would unblock."""
    gaps = []
    for r in con.execute("SELECT modality, status, detail FROM coverage WHERE structure_id=? AND status!='data_backed'",
                         (structure_id,)):
        if r["modality"] == "anatomy":
            continue
        gaps.append({"modality": r["modality"], "status": r["status"], "detail": r["detail"]})
    return gaps


