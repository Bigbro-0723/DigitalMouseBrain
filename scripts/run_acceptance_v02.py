"""v0.2 acceptance: analytic verification, real-network conservation, BC sensitivity.

Run:  python scripts/run_acceptance_v02.py
Writes data/derived/acceptance_v02.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from refbrain import bc, store  # noqa: E402
from refbrain.bench import Timer, peak_rss_mb  # noqa: E402
from refbrain.hemodynamics import HydraulicNetwork  # noqa: E402

DB = ROOT / "data" / "derived" / "refbrain.sqlite"
DERIVED = ROOT / "data" / "derived"
NET = "RB:VNW:BOAS2014-AMIRA"


def check_analytic() -> dict:
    """Re-run the closed-form checks in-process (not from a stale report file)."""
    import verify_solver as vs
    cases = [vs.case_units_and_resistance(), vs.case_physiological_anchor(),
             vs.case_viscosity_reference(), vs.case_two_branch_parallel(),
             vs.case_two_branch(), vs.case_three_generation_tree()]
    return {
        "cases": {c["name"]: {"pass": c["pass"], "max_rel_error": c.get("max_rel_error")} for c in cases},
        "max_rel_error_over_all": max((c.get("max_rel_error") or 0.0) for c in cases),
        "pass": all(c["pass"] for c in cases),
    }


def check_real_network(sqlite_path=DB) -> dict:
    """Solve the stored network with BC set A and report the conservation error."""
    con = store.connect(sqlite_path)
    with Timer() as t:
        built = bc.build(con, NET, "A_depth_graded")
        net = HydraulicNetwork(built["segments"], built["boundaries"])
        rep = net.solve()
    seg_ids_db = {r["segment_id"] for r in con.execute("SELECT segment_id FROM vessels WHERE network_id=?", (NET,))}
    solved_ids = {s.segment_id for s in built["segments"]}
    return {
        "n_segments": rep["n_segments"],
        "n_nodes": rep["n_nodes"],
        "wall_s": round(t.seconds, 3),
        "max_abs_residual_nl_min": rep["conservation"]["max_abs_residual_nl_min"],
        "max_residual_over_mean_flow": rep["conservation"]["max_residual_over_mean_segment_flow"],
        "global_imbalance_nl_min": rep["boundary_flux"]["imbalance_nl_min"],
        "total_inflow_nl_min": rep["boundary_flux"]["inflow_nl_min"],
        "re_max": net.reynolds()["max"],
        "segment_ids_are_v0_1_ids": solved_ids.issubset(seg_ids_db),
        "n_ids_not_in_v0_1": len(solved_ids - seg_ids_db),
        "pass": (rep["conservation"]["max_residual_over_mean_segment_flow"] < 1e-8
                 and abs(rep["boundary_flux"]["imbalance_nl_min"]) < 1e-6
                 and solved_ids.issubset(seg_ids_db)),
    }


def check_no_second_network(node_only: bool = False) -> dict:
    """v0.2 must not invent a network: exactly one network row, and flow rows only for it."""
    con = store.connect(DB)
    nets = [dict(r) for r in con.execute("SELECT * FROM networks")]
    bad = con.execute(
        "SELECT COUNT(*) c FROM flow_results f JOIN vessels v ON v.segment_id=f.segment_id "
        "WHERE v.network_id != ?", (NET,)).fetchone()["c"]
    runs = store.flow_runs(con)
    return {
        "n_networks": len(nets),
        "network_ids": [n["network_id"] for n in nets],
        "flow_rows_outside_that_network": bad,
        "runs": [r["run_id"] for r in runs],
        "pass": len(nets) == 1 and bad == 0 and len(runs) >= 2,
    }


def check_sensitivity(sqlite_path=DB) -> dict:
    con = store.connect(sqlite_path)
    runs = [r["run_id"] for r in store.flow_runs(con)]
    if len(runs) < 2:
        return {"pass": False, "reason": "fewer than two runs stored"}
    a = store.flow_map(con, runs[0])
    b = store.flow_map(con, runs[1])
    keys = sorted(set(a) & set(b))
    qa = np.array([a[k] for k in keys])
    qb = np.array([b[k] for k in keys])
    n_rev = int(np.sum(np.sign(qa) != np.sign(qb)))
    top_a = set(np.array(keys)[np.argsort(-np.abs(qa))[:20]])
    top_b = set(np.array(keys)[np.argsort(-np.abs(qb))[:20]])
    return {
        "run_a": runs[0], "run_b": runs[1],
        "n_shared_segments": len(keys),
        "n_direction_reversals": n_rev,
        "direction_agreement": float(1 - n_rev / len(keys)),
        "pearson_r": float(np.corrcoef(qa, qb)[0, 1]),
        "top20_overlap": len(top_a & top_b),
        "pass": len(keys) > 1000,
    }


def main() -> int:
    results = {}
    for name, fn in (("analytic_solver_checks", check_analytic),
                     ("real_network_conservation", check_real_network),
                     ("single_network_reuse", check_no_second_network),
                     ("two_boundary_condition_sensitivity", check_sensitivity)):
        with Timer() as t:
            res = fn()
        res["elapsed_s"] = round(t.seconds, 3)
        results[name] = res
        print(f"[{'PASS' if res['pass'] else 'FAIL'}] {name} ({res['elapsed_s']}s)")
    results["all_pass"] = all(r["pass"] for r in results.values() if isinstance(r, dict))
    results["peak_rss_mb"] = round(peak_rss_mb() or -1, 1)
    (DERIVED / "acceptance_v02.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(json.dumps(results, indent=2))
    print(f"\nall_pass = {results['all_pass']}")
    return 0 if results["all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
