"""Run the three v0.1 acceptance checks and record measured evidence.

Run:  python scripts/run_acceptance.py
Writes data/derived/acceptance_report.json
"""
from __future__ import annotations

import json
import socket
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from refbrain import store  # noqa: E402
import importlib  # noqa: E402

from refbrain.bench import Timer, peak_rss_mb  # noqa: E402

DB = ROOT / "data" / "derived" / "refbrain.sqlite"
DERIVED = ROOT / "data" / "derived"
SEGMENT = "RB:VES:BOAS2014-AMIRA:1"


def check_non_vascular() -> dict:
    """Acceptance (1): answer a non-vascular question with the vessel layer off."""
    con = store.connect(DB)
    touched = []
    con.set_trace_callback(lambda sql: touched.append(sql.lower()) if "vessel" in sql.lower() else None)
    row = con.execute("SELECT * FROM structures WHERE acronym='SSp'").fetchone()
    sid = row["structure_id"]
    subtree = {sid}
    stack = [sid]
    while stack:
        cur = stack.pop()
        for r in con.execute("SELECT structure_id FROM structures WHERE parent_id=?", (cur,)):
            if r["structure_id"] not in subtree:
                subtree.add(r["structure_id"])
                stack.append(r["structure_id"])
    rows = [r for r in store.projections_from(con, "SSp", limit=50)
            if r["structure_id"] not in subtree and r["has_voxels"]]
    con.set_trace_callback(None)
    return {
        "question": "strongest extra-SSp projection targets of SSp injections",
        "vessel_tables_read": len(touched),
        "answer_top5": [{"target": r["acronym"], "projection_density": round(r["projection_density"], 5)}
                        for r in rows[:5]],
        "trace_source": "Allen Mouse Brain Connectivity Atlas, experiment-level unionize table",
        "pass": len(rows) > 0 and len(touched) == 0,
    }


def check_vessel() -> dict:
    """Acceptance (2): one segment -> geometry, units, adjacent nodes, source."""
    con = store.connect(DB)
    d = store.vessel_detail(con, SEGMENT)
    seg = d["segment"]
    ok = (seg["length_um"] > 0 and seg["radius_um"] > 0 and len(d["nodes"]) == 2
          and len(d["adjacent_segments"]) > 0 and len(d["evidence"]) >= 2)
    return {
        "segment_id": SEGMENT,
        "geometry": {"length_um": round(seg["length_um"], 4), "diameter_um": round(seg["diameter_um"], 4),
                     "radius_um": round(seg["radius_um"], 4), "surface_area_um2": round(seg["surface_area_um2"], 2)},
        "units": "um (length, diameter, radius), um^2 (surface area)",
        "nodes": [{"node_id": n["node_id"], "xyz_um": [round(n["x_um"], 2), round(n["y_um"], 2), round(n["z_um"], 2)],
                   "degree": n["degree"]} for n in d["nodes"]],
        "adjacent_segments": [a["segment_id"] for a in d["adjacent_segments"]][:8],
        "evidence": [{"evidence_id": e["evidence_id"], "status": e["status"], "source": e["source_name"]}
                     for e in d["evidence"]],
        "registration": d["registration"]["kind"],
        "pass": ok,
    }


def check_offline() -> dict:
    """Acceptance (3): rebuild from cached inputs with the network disabled.

    The rebuild goes to a scratch directory, so this check can never damage the
    live store; the result is compared row-by-row against it.
    """
    import os
    import shutil
    import tempfile

    original_connect = socket.socket.connect

    def blocked(self, *args, **kwargs):
        raise OSError("network disabled for the offline acceptance check")

    live = store.connect(DB)
    live_counts = {t: live.execute(f"SELECT COUNT(*) c FROM {t}").fetchone()["c"]
                   for t in ("structures", "vessels", "vessel_nodes", "evidence", "projections", "coverage")}
    live_ids = {r["segment_id"] for r in live.execute("SELECT segment_id FROM vessels")}

    tmp = Path(tempfile.mkdtemp(prefix="refbrain_offline_"))
    os.environ["REFBRAIN_OUT"] = str(tmp)
    socket.socket.connect = blocked
    try:
        sys.modules.pop("build_reference", None)
        build = importlib.import_module("build_reference")
        with Timer() as t:
            rc = build.main()
    finally:
        socket.socket.connect = original_connect
        os.environ.pop("REFBRAIN_OUT", None)

    scratch = store.connect(tmp / "refbrain.sqlite")
    scratch_counts = {t: scratch.execute(f"SELECT COUNT(*) c FROM {t}").fetchone()["c"]
                      for t in live_counts}
    scratch_ids = {r["segment_id"] for r in scratch.execute("SELECT segment_id FROM vessels")}
    rep = json.loads((tmp / "build_report.json").read_text())
    shutil.rmtree(tmp, ignore_errors=True)
    return {
        "description": "full rebuild with socket.connect disabled, into a scratch directory",
        "return_code": rc,
        "wall_s": round(t.seconds, 2),
        "peak_rss_mb": round(peak_rss_mb() or -1, 1),
        "live_row_counts": live_counts,
        "rebuilt_row_counts": scratch_counts,
        "row_counts_identical": live_counts == scratch_counts,
        "segment_id_sets_identical": live_ids == scratch_ids,
        "rebuild_checks": rep.get("checks"),
        "pass": rc == 0 and live_counts == scratch_counts and live_ids == scratch_ids,
    }


def main() -> int:
    results = {}
    for name, fn in (("non_vascular_query", check_non_vascular),
                     ("vessel_segment_query", check_vessel),
                     ("offline_rebuild", check_offline)):
        with Timer() as t:
            res = fn()
        res["elapsed_s"] = round(t.seconds, 3)
        results[name] = res
        print(f"[{'PASS' if res.get('pass') else 'FAIL'}] {name} ({res['elapsed_s']}s)")
    results["all_pass"] = all(r.get("pass") for r in results.values() if isinstance(r, dict))
    results["peak_rss_mb_process"] = round(peak_rss_mb() or -1, 1)
    results["generated_at"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    (DERIVED / "acceptance_report.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in results.items() if k != "offline_rebuild"}, indent=2)[:2000])
    print(f"\nall_pass = {results['all_pass']}")
    return 0 if results["all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

