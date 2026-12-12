"""Build the v0.1 reference brain store.

Run:  python scripts/build_reference.py
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import numpy as np

from refbrain import allen, ids, store
from refbrain.bench import Timer, peak_rss_mb
from refbrain.ccf import AnnotationIndex, StructureGraph
from refbrain.evidence import Evidence
from refbrain.vascular import VascularNetwork

RAW = ROOT / "data" / "raw"
# Input caches (Allen API responses, per-label voxel statistics). These are
# inputs to the build, so they are shared and not redirected by REFBRAIN_OUT.
CACHE = ROOT / "data" / "derived" / "cache"
# REFBRAIN_OUT lets the offline-reproducibility check rebuild into a scratch
# directory without touching the live store.
DERIVED = Path(os.environ.get("REFBRAIN_OUT", str(ROOT / "data" / "derived")))
DEMO_REGION = "SSp"

ALLEN_TERMS = "Allen Institute Terms of Use"
ALLEN_TERMS_URL = "https://alleninstitute.org/terms-of-use"
VESSEL_LICENSE = ("no LICENSE file in the source repository; the author's NetFlowV2 README states "
                  "free use with acknowledgement and non-commercial terms")
VESSEL_LICENSE_URL = "https://github.com/secomb/NetFlowV2/blob/master/README.md"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def dataset_rows() -> list[dict]:
    rows = []
    specs = [
        ("allen_ccf2017_structure_graph.json", "Allen CCF 2017 structure ontology",
         "structure_graph_download/1", "http://api.brain-map.org/api/v2/structure_graph_download/1.json",
         ALLEN_TERMS, ALLEN_TERMS_URL, "Mus musculus"),
        ("annotation_10.nrrd", "Allen CCF 2017 annotation volume, 10 um",
         "ccf_2017/annotation_10", "https://download.alleninstitute.org/informatics-archive/current-release/mouse_ccf/annotation/ccf_2017/annotation_10.nrrd",
         ALLEN_TERMS, ALLEN_TERMS_URL, "Mus musculus"),
        ("Boas2014_brain_network.dat", "Microvascular network traced from a Boas-lab two-photon stack (Amira HxSpatialGraph), redistributed with Secomb AddNetworkBdySegs",
         "AddNetworkBdySegs@master", "https://github.com/secomb/AddNetworkBdySegs",
         VESSEL_LICENSE, VESSEL_LICENSE_URL, "Mus musculus (inferred)"),
    ]
    for fname, name, version, url, lic, lic_url, species in specs:
        path = RAW / fname
        if not path.exists():
            raise FileNotFoundError(f"missing {path}; run scripts/fetch_data.py")
        rows.append({
            "dataset_id": fname, "name": name, "version": version, "url": url,
            "license": lic, "license_url": lic_url, "species": species,
            "bytes": path.stat().st_size, "sha256": sha256(path),
            "retrieved_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "note": "",
        })
    return rows


def coverage_rows(structures: list[dict], ssp_id: str, ssp_descendants: set[str],
                  has_projections: bool, has_vessels: bool) -> list[dict]:
    rows = []
    for st in structures:
        sid = st["structure_id"]
        in_ssp = sid == ssp_id or sid in ssp_descendants
        if st["volume_um3"] and st["volume_um3"] > 0:
            rows.append({"structure_id": sid, "modality": "anatomy", "status": "data_backed",
                         "detail": "CCF 2017 annotation (%s)" % ("own voxels" if st["has_voxels"] else "aggregated from children")})
        else:
            rows.append({"structure_id": sid, "modality": "anatomy", "status": "atlas_only",
                         "detail": "present in the CCF ontology; no labelled voxels in this annotation release"})
        rows.append({"structure_id": sid, "modality": "cells", "status": "not_covered",
                     "detail": "no cell-type composition dataset ingested in v0.1"})
        rows.append({"structure_id": sid, "modality": "projections",
                     "status": "data_backed" if (in_ssp and has_projections) else "not_covered",
                     "detail": "Allen Mouse Brain Connectivity Atlas, SSp injections" if (in_ssp and has_projections)
                               else "no projection dataset ingested for this structure in v0.1"})
        rows.append({"structure_id": sid, "modality": "vasculature",
                     "status": "data_backed" if (in_ssp and has_vessels) else "not_covered",
                     "detail": "610x610x660 um 2P block, region-level attachment only" if (in_ssp and has_vessels)
                               else "no vascular network ingested for this structure in v0.1"})
        rows.append({"structure_id": sid, "modality": "fluid",
                     "status": "not_covered",
                     "detail": "ventricular/CSF compartment declared in the schema, no dataset ingested"})
    return rows


def main() -> int:
    t_start = time.perf_counter()
    DERIVED.mkdir(parents=True, exist_ok=True)
    report = {"steps": {}, "warnings": []}

    with Timer() as t:
        graph = StructureGraph(RAW / "allen_ccf2017_structure_graph.json")
    report["steps"]["structure_graph_s"] = round(t.seconds, 2)
    print(f"structures: {len(graph)}")

    with Timer() as t:
        ann = AnnotationIndex(RAW / "annotation_10.nrrd")
    report["steps"]["annotation_load_s"] = round(t.seconds, 2)
    print(f"annotation: shape={ann.shape} spacing={ann.spacing}")

    cache = CACHE / "label_stats.json"
    CACHE.mkdir(parents=True, exist_ok=True)
    with Timer() as t:
        if cache.exists():
            stats = {int(k): v for k, v in json.loads(cache.read_text()).items()}
            print(f"label stats: cached ({len(stats)} labels)")
        else:
            stats = ann.label_stats()
            cache.write_text(json.dumps({str(k): v for k, v in stats.items()}))
            print(f"label stats: computed ({len(stats)} labels)")
    report["steps"]["label_stats_s"] = round(t.seconds, 2)

    # ---- structures + volumes
    own = {int(k): v for k, v in stats.items()}
    rows = []
    for st in graph.flat.values():
        info = own.get(st.allen_id)
        rows.append({
            "structure_id": st.id, "allen_id": st.allen_id, "acronym": st.acronym, "name": st.name,
            "parent_id": ids.structure_id(st.parent_allen_id) if st.parent_allen_id else None,
            "st_level": st.st_level, "graph_order": st.graph_order,
            "has_voxels": 1 if info else 0,
            "volume_um3": info["n_voxels"] * 1000.0 if info else 0.0,
            "centroid_ap_um": info["centroid_vox"][0] * 10.0 if info else None,
            "centroid_dv_um": info["centroid_vox"][1] * 10.0 if info else None,
            "centroid_ml_um": info["centroid_vox"][2] * 10.0 if info else None,
            "color_hex": st.color_hex,
        })
    by_id = {r["structure_id"]: r for r in rows}
    children = {}
    for r in rows:
        if r["parent_id"]:
            children.setdefault(r["parent_id"], []).append(r["structure_id"])

    def aggregate(sid: str) -> float:
        row = by_id[sid]
        if row["_agg"] is None:
            row["_agg"] = row["volume_um3"] + sum(aggregate(c) for c in children.get(sid, []))
        return row["_agg"]

    for r in rows:
        r["_agg"] = None
    for r in rows:
        r["volume_um3"] = aggregate(r["structure_id"])
    for r in rows:
        r.pop("_agg")

    # ---- vessel network
    with Timer() as t:
        net = VascularNetwork(RAW / "Boas2014_brain_network.dat")
    report["steps"]["network_parse_s"] = round(t.seconds, 2)
    summary = net.summary()
    print(f"network: {summary['n_nodes']} nodes, {summary['n_segments']} segments, "
          f"{summary['n_connected_components']} component(s)")

    # ---- Allen projection ingest
    ssp = graph.by_acronym[DEMO_REGION]
    ssp_desc = set(graph.descendants(ssp.allen_id))
    labelled_desc = [i for i in ssp_desc if i in own]
    proj_data = {}
    try:
        with Timer() as t:
            proj_data = allen.ingest(CACHE, labelled_desc, max_datasets=3)
        report["steps"]["projection_ingest_s"] = round(t.seconds, 2)
        print(f"projections: {len(proj_data)} dataset(s)")
    except Exception as exc:  # network may be unavailable; the store stays honest
        report["warnings"].append(f"projection ingest failed: {exc}")
        print(f"projections: ingest failed ({exc})")

    # ---- write store
    con = store.create(DERIVED / "refbrain.sqlite")
    store.insert_many(con, "datasets", dataset_rows())
    store.insert_many(con, "structures", rows)

    con.execute(
        "INSERT INTO networks VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
        (ids.network_id(), "Boas2014 cortex block (Amira trace)", net.header["provenance"],
         "Mus musculus (inferred)", len(net.nodes), len(net.segments),
         net.header["box_um"][0], net.header["box_um"][1], net.header["box_um"][2],
         summary["total_length_um"], "region_level_only", ssp.id))

    node_rows = [{"node_id": n.id, "network_id": ids.network_id(), "node_key": n.node_key,
                  "x_um": n.x, "y_um": n.y, "z_um": n.z,
                  "degree": net.degree(n.node_key),
                  "is_terminal": 1 if net.degree(n.node_key) == 1 else 0}
                 for n in net.nodes.values()]
    store.insert_many(con, "vessel_nodes", node_rows)

    vessel_rows, evidence_rows = [], []
    for seg in net.segments.values():
        mid = net.midpoint(seg)
        vessel_rows.append({
            "segment_id": seg.id, "network_id": ids.network_id(), "seg_key": seg.seg_key,
            "type_code": seg.type_code, "node_a": ids.node_id(seg.node_a), "node_b": ids.node_id(seg.node_b),
            "diameter_um": seg.diameter_um, "radius_um": seg.radius_um, "length_um": net.length_um(seg),
            "mid_x_um": mid[0], "mid_y_um": mid[1], "mid_z_um": mid[2],
            "surface_area_um2": net.surface_area_um2(seg), "volume_um3": net.volume_um3(seg),
        })
        evidence_rows.append(Evidence.make(
            seg.id, "vessel_segment", "Secomb AddNetworkBdySegs / Boas2014 stack", "AddNetworkBdySegs@master",
            "https://github.com/secomb/AddNetworkBdySegs", VESSEL_LICENSE, "Mus musculus (inferred)",
            "observed", units="um", spatial_scale="segment, 1-30 um diameter",
            method="two-photon microscopy + Amira HxSpatialGraph skeleton, diameters from image",
            specimen="single cortical block, 610x610x660 um",
            note="diameter and node coordinates transcribed from the file; not re-measured here").as_row())
        evidence_rows.append(Evidence.make(
            seg.id, "vessel_segment_length", "derived from node coordinates", "v0.1",
            "https://github.com/secomb/AddNetworkBdySegs", VESSEL_LICENSE, "Mus musculus (inferred)",
            "derived", units="um", spatial_scale="segment",
            method="Euclidean distance between endpoint nodes (straight-line approximation)",
            note="curved segments are approximated by straight lines; no centreline arc length available").as_row())
    store.insert_many(con, "vessels", vessel_rows)
    store.insert_many(con, "evidence", evidence_rows)

    reg_ev = Evidence.make(
        ids.network_id(), "vascular_network", "this project", "v0.1", "docs/METHOD.md",
        VESSEL_LICENSE, "Mus musculus (inferred)", "inferred", units="",
        spatial_scale="region",
        method="region-level attachment by anatomy of the source block",
        note="no registration transform is known; the block is NOT placed in CCF coordinates")
    con.execute("INSERT INTO registration VALUES (?,?,?,?)",
                (ids.network_id(), "region_level_only", "none",
                 "Attached to SSp by the anatomy of the source stack only. Coordinates are local to the "
                 "610x610x660 um block and are not CCF coordinates; overlaying them on the atlas would be fabricated."))
    con.execute("INSERT INTO evidence VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", tuple(reg_ev.as_row().values()))
    con.execute("INSERT INTO evidence VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", tuple(Evidence.make(
        ssp.id, "structure", "Allen CCF 2017 structure ontology", "structure_graph_download/1",
        "http://api.brain-map.org/api/v2/structure_graph_download/1.json", ALLEN_TERMS, ALLEN_TERMS_URL,
        "observed", units="", spatial_scale="region", method="curated reference ontology").as_row().values()))
    con.execute("INSERT INTO evidence VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", tuple(Evidence.make(
        ssp.id, "structure_volume", "Allen CCF 2017 annotation (10 um)", "ccf_2017/annotation_10",
        "https://download.alleninstitute.org/informatics-archive/current-release/mouse_ccf/annotation/ccf_2017/annotation_10.nrrd",
        ALLEN_TERMS, ALLEN_TERMS_URL, "derived", units="um^3", spatial_scale="10 um voxel",
        method="voxel counting over the structure and its descendants").as_row().values()))

    # ---- projections
    proj_rows, proj_evidence = [], []
    for ds, payload in proj_data.items():
        inj_allen = int(payload["injection"]["structure_id"])
        inj_struct = graph.flat[inj_allen]
        ev = Evidence.make(
            ids.projection_id(ds, inj_allen), "projection_dataset",
            "Allen Mouse Brain Connectivity Atlas", f"experiment {ds}",
            f"https://connectivity.brain-map.org/experiment/show/{ds}", ALLEN_TERMS, ALLEN_TERMS_URL,
            "observed", units="dimensionless", spatial_scale="structure-level summary",
            method="AAV tracing, serial two-photon imaging, registered to CCF 2017",
            specimen=f"single experiment, injection in {inj_struct.acronym}",
            note="population-level projection density, not a cell-resolution connectome")
        proj_evidence.append(ev.as_row())
        seen_targets: dict[int, dict] = {}
        for r in payload["unionizes"]:
            if r.get("is_injection"):
                continue
            target = graph.flat.get(int(r["structure_id"]))
            if target is None:
                continue
            acc = seen_targets.setdefault(target.allen_id, {"d": 0.0, "v": 0.0, "n": 0.0, "k": 0})
            acc["d"] += float(r["projection_density"])
            acc["v"] += float(r["projection_volume"])
            acc["n"] += float(r["normalized_projection_volume"])
            acc["k"] += 1
        for allen_target, acc in seen_targets.items():
            target = graph.flat[allen_target]
            k = acc["k"]
            proj_rows.append({
                "projection_id": ids.projection_id(ds, target.allen_id), "dataset_id": str(ds),
                "injection_structure_id": ssp.id, "target_structure_id": target.id,
                "projection_density": acc["d"] / k,
                "projection_volume": acc["v"],
                "normalized_projection_volume": acc["n"] / k,
                "evidence_id": ev.id,
            })
    store.insert_many(con, "projections", proj_rows)
    store.insert_many(con, "evidence", proj_evidence)

    # ---- coverage
    ssp_desc_ids = {ids.structure_id(i) for i in ssp_desc}
    store.insert_many(con, "coverage", coverage_rows(rows, ssp.id, ssp_desc_ids, bool(proj_rows), True))

    # ---- fast 100 um query index
    store.save_label_index(DERIVED, ann.downsample(10))

    # ---- whole-brain renders (the atlas is global; the vessel block is local)
    from refbrain import wholebrain
    with Timer() as t:
        pngs = wholebrain.write_pngs(con, DERIVED, store.load_label_index(DERIVED))
    report["steps"]["whole_brain_png_s"] = round(t.seconds, 2)
    report["whole_brain_pngs"] = {k: v for k, v in pngs.items()}

    con.commit()
    con.execute("VACUUM")
    con.close()

    # ---- plausibility checks recorded, not assumed
    depth = net.header["box_um"][2]
    report["checks"] = {
        "network_box_um": list(net.header["box_um"]),
        "block_depth_um": depth,
        "declared_vs_parsed_segments": [net.header["n_segments_declared"], summary["n_segments"]],
        "declared_vs_parsed_nodes": [net.header["n_nodes_declared"], summary["n_nodes"]],
        "n_connected_components": summary["n_connected_components"],
        "terminal_node_fraction": round(summary["n_boundary_nodes"] / summary["n_nodes"], 4),
        "ssp_volume_mm3": round(by_id[ssp.id]["volume_um3"] / 1e9, 3),
        "projection_rows": len(proj_rows),
    }
    report["peak_rss_mb"] = round(peak_rss_mb() or -1, 1)
    report["wall_s"] = round(time.perf_counter() - t_start, 2)
    (DERIVED / "build_report.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

