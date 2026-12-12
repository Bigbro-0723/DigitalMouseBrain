"""Command line interface for the v0.1 reference brain.

Examples:
  python -m refbrain.cli region-at --ap 3000 --dv 1500 --ml 3000
  python -m refbrain.cli region SSp
  python -m refbrain.cli ask --region SSp --no-vessels
  python -m refbrain.cli vessel RB:VES:BOAS2014-AMIRA:1
  python -m refbrain.cli coverage --region SSp
  python -m refbrain.cli demo --out data/derived/demo.html
  python -m refbrain.cli stats
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from . import demo, store

ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "data" / "derived" / "refbrain.sqlite"
DERIVED = ROOT / "data" / "derived"


def _con():
    if not DB.exists():
        raise SystemExit(f"store not found: {DB}\nrun: python scripts/fetch_data.py && python scripts/build_reference.py")
    return store.connect(DB)


def _print(obj):
    print(json.dumps(obj, indent=2, ensure_ascii=False, default=str))


def _subtree(con, structure_id: str) -> set[str]:
    out, stack = set(), [structure_id]
    while stack:
        cur = stack.pop()
        out.add(cur)
        stack.extend(r["structure_id"] for r in con.execute(
            "SELECT structure_id FROM structures WHERE parent_id=?", (cur,)))
    return out


def cmd_region(args):
    con = _con()
    profile = store.region_profile(con, args.region)
    _print({
        "structure": profile["structure"],
        "coverage": profile["coverage"],
        "children": [{"acronym": c["acronym"], "volume_mm3": round((c["volume_um3"] or 0) / 1e9, 4)}
                     for c in profile["children"]],
        "projections": store.projections_from(con, args.region, limit=args.top),
        "vessel_network": profile["networks"],
        "gaps": store.missing_fields(con, profile["structure"]["structure_id"]),
    })


def cmd_region_at(args):
    _print(store.region_at(_con(), DERIVED, args.ap, args.dv, args.ml))


def cmd_ask(args):
    """Non-vascular question: strongest external projection targets of a region."""
    con = _con()
    profile = store.region_profile(con, args.region)
    sid = profile["structure"]["structure_id"]
    subtree = _subtree(con, sid)
    # parent rows (e.g. "SS") duplicate their children; rank only leaf-level structures
    ancestors = {s["structure_id"] for s in store.ancestors(con, sid)[1:]}
    targets = [t for t in store.projections_from(con, args.region, limit=400)
               if t["structure_id"] not in subtree and t["structure_id"] not in ancestors
               and t["has_voxels"]][: args.top]
    out = {
        "question": f"Which regions outside {profile['structure']['acronym']} receive the strongest projections "
                    f"from {profile['structure']['acronym']} injections?",
        "vessel_layer_used": not args.no_vessels,
        "answer": [
            {"rank": i + 1, "target": t["acronym"], "name": t["name"],
             "projection_density": round(t["projection_density"], 5),
             "n_datasets": t["n_datasets"],
             "sources": [{"evidence_id": t["evidence_id"],
                          "source": "Allen Mouse Brain Connectivity Atlas",
                          "version": "experiment-level unionize table (CCF 2017)"}]}
            for i, t in enumerate(targets)],
        "provenance": {
            "anatomy": "Allen CCF 2017 structure ontology",
            "projections": "Allen Mouse Brain Connectivity Atlas (ProjectionStructureUnionize)",
            "caveat": "population-level axonal projection density, not a cell-resolution connectome",
        },
    }
    if args.no_vessels:
        out["note"] = "computed with the vascular layer explicitly disabled; no vascular table was read"
    _print(out)


def cmd_vessel(args):
    con = _con()
    detail = store.vessel_detail(con, args.segment_id)
    detail["flows"] = store.flow_for_segment(con, args.segment_id)
    _print(detail)


def cmd_flow(args):
    con = _con()
    if args.run_id:
        run = store.flow_run(con, args.run_id)
        if run is None:
            raise SystemExit(f"unknown run: {args.run_id}\navailable: "
                             + ", ".join(r["run_id"] for r in store.flow_runs(con)))
        run["top_segments"] = sorted(
            ((sid, q) for sid, q in store.flow_map(con, args.run_id).items()),
            key=lambda kv: -abs(kv[1]))[: args.top]
        run["top_segments"] = [{"segment_id": s, "flow_nl_min": round(q, 4)} for s, q in run["top_segments"]]
        _print(run)
    else:
        _print([{k: r[k] for k in ("run_id", "bc_set", "title", "n_inlets", "n_outlets",
                                   "total_inflow_nl_min", "max_residual_nl_min", "wall_s")}
                for r in store.flow_runs(con)])


def cmd_coverage(args):
    _print(store.coverage_report(_con(), args.region))


def cmd_demo(args):
    path = demo.write_demo(_con(), args.out, region=args.region)
    print(f"wrote {path} ({path.stat().st_size/1e6:.2f} MB)")


def cmd_atlas(args):
    """Whole-brain slices: write PNGs and report what they contain."""
    from . import wholebrain
    con = _con()
    index = store.load_label_index(DERIVED)
    if args.png:
        out = wholebrain.write_pngs(con, DERIVED, index, highlight_ssp=not args.no_ssp)
        _print(out)
    payload = wholebrain.build_payload(con, DERIVED, slices_per_plane=args.slices)
    _print({
        "volume_voxels": payload["volume_voxels"],
        "voxel_um": payload["voxel_um"],
        "field_of_view_mm": {k: round(v / 1000, 2) for k, v in payload["fields_um"].items()},
        "n_structures_in_ontology": payload["n_structures"],
        "n_labels_present": len(payload["labels"]),
        "labelled_fraction": payload["labelled_fraction"],
        "planes": {p: [{"index": s["index"], "position_um": s["position_um"],
                        "labelled_fraction": s["labelled_fraction"]} for s in ss]
                   for p, ss in payload["planes"].items()},
    })


def cmd_stats(args):
    con = _con()
    counts = {t: con.execute(f"SELECT COUNT(*) c FROM {t}").fetchone()["c"]
              for t in ("structures", "vessels", "vessel_nodes", "evidence", "projections", "coverage")}
    net = con.execute("SELECT * FROM networks").fetchone()
    _print({"row_counts": counts, "network": dict(net) if net else None})


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("region", help="profile of one structure")
    p.add_argument("region", nargs="?", default="SSp")
    p.add_argument("--top", type=int, default=10)
    p.set_defaults(func=cmd_region)

    p = sub.add_parser("region-at", help="structure at a CCF coordinate (100 um index)")
    p.add_argument("--ap", type=float, required=True)
    p.add_argument("--dv", type=float, required=True)
    p.add_argument("--ml", type=float, required=True)
    p.set_defaults(func=cmd_region_at)

    p = sub.add_parser("ask", help="answer a non-vascular question from the store")
    p.add_argument("--region", default="SSp")
    p.add_argument("--top", type=int, default=8)
    p.add_argument("--no-vessels", action="store_true", help="assert the vascular layer is off")
    p.set_defaults(func=cmd_ask)

    p = sub.add_parser("vessel", help="geometry, neighbours and evidence of one segment")
    p.add_argument("segment_id")
    p.set_defaults(func=cmd_vessel)

    p = sub.add_parser("coverage", help="coverage status per modality")
    p.add_argument("--region", default=None)
    p.set_defaults(func=cmd_coverage)

    p = sub.add_parser("demo", help="write the static offline HTML demo")
    p.add_argument("--out", default=str(DERIVED / "demo.html"))
    p.add_argument("--region", default="SSp")
    p.set_defaults(func=cmd_demo)

    p = sub.add_parser("stats", help="row counts")
    p.set_defaults(func=cmd_stats)

    p = sub.add_parser("flow", help="list simulated flow runs, or show one run")
    p.add_argument("--run-id", default=None)
    p.add_argument("--top", type=int, default=10)
    p.set_defaults(func=cmd_flow)

    p = sub.add_parser("atlas", help="whole-brain slices: PNGs + coverage of the atlas volume")
    p.add_argument("--png", action="store_true", help="(re)write whole_brain_*.png")
    p.add_argument("--no-ssp", action="store_true", help="do not outline SSp")
    p.add_argument("--slices", type=int, default=6)
    p.set_defaults(func=cmd_atlas)

    args = ap.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
