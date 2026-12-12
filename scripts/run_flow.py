"""Run steady-state flow on the v0.1 network under two boundary-condition sets.

Run:  python scripts/run_flow.py
Reads the existing `RB:VES:...` identifiers from data/derived/refbrain.sqlite,
writes flow_runs / flow_results / flow_boundaries, and a sensitivity report.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from refbrain import bc, store  # noqa: E402
from refbrain.bench import Timer, peak_rss_mb  # noqa: E402
from refbrain.hemodynamics import H_DISCHARGE_REF, HydraulicNetwork, velocity_mm_s  # noqa: E402

DB = ROOT / "data" / "derived" / "refbrain.sqlite"
DERIVED = ROOT / "data" / "derived"
NETWORK_ID = "RB:VNW:BOAS2014-AMIRA"
RUNS = ["A_depth_graded", "B_uniform_outlet"]

MODEL_TEXT = ("steady laminar Poiseuille flow, rigid cylinders, homogeneous blood; "
              "eta = Pries-Secomb 1994 apparent viscosity at fixed HD; no phase separation, "
              "no autoregulation, no pulsatility")


def run_one(con, bc_set: str, crop_depth_um=None) -> tuple[dict, dict]:
    built = bc.build(con, NETWORK_ID, bc_set, crop_depth_um=crop_depth_um)
    net = HydraulicNetwork(built["segments"], built["boundaries"])
    with Timer() as t:
        report = net.solve()
    reyn = net.reynolds()
    spec = built["spec"]

    inlets = [b for b in built["boundaries"] if b.pressure_mmhg == spec["inlet_pressure_mmhg"]]
    outlets = [b for b in built["boundaries"] if b.pressure_mmhg != spec["inlet_pressure_mmhg"]]
    run_id = f"FLOW:{NETWORK_ID.split(':')[-1]}:{bc_set}"
    run_values = (run_id, NETWORK_ID, bc_set, spec["title"],
                  "direct dense Gaussian elimination (numpy.linalg.solve)",
                  MODEL_TEXT, "um, mmHg, nl/min, cP", H_DISCHARGE_REF,
                  report["n_nodes"], report["n_segments"], len(inlets), len(outlets),
                  spec["inlet_pressure_mmhg"], spec["outlet_pressure_surface_mmhg"],
                  spec["outlet_pressure_deep_mmhg"],
                  built["crop"].max_segment_mid_z_um if built["crop"] else None,
                  report["conservation"]["max_abs_residual_nl_min"],
                  report["conservation"]["max_residual_over_mean_segment_flow"],
                  report["flow_nl_min"]["total_inlet"], round(t.seconds, 3),
                  time.strftime("%Y-%m-%dT%H:%M:%S"),
                  spec["rationale"] + " | crop: " + (
                      f"depth<={built['crop'].max_segment_mid_z_um:.0f} um, {built['crop'].new_cut_nodes} new cut faces"
                      if built["crop"] else "none"))
    con.execute(f"INSERT OR REPLACE INTO flow_runs VALUES ({','.join('?' * len(run_values))})", run_values)
    con.execute("DELETE FROM flow_results WHERE run_id=?", (run_id,))
    con.execute("DELETE FROM flow_boundaries WHERE run_id=?", (run_id,))
    rows = []
    for s in built["segments"]:
        q = net.flow[s.segment_id]
        dp = net.pressure[net.index[s.node_a]] - net.pressure[net.index[s.node_b]]
        rows.append((run_id, s.segment_id, q, 1 if q >= 0 else -1,
                     velocity_mm_s(q, s.diameter_um), dp, s.viscosity_cp,
                     reyn["per_segment"][s.segment_id], "simulated"))
    con.executemany("INSERT INTO flow_results VALUES (?,?,?,?,?,?,?,?,?)", rows)
    con.executemany("INSERT INTO flow_boundaries VALUES (?,?,?,?,?)",
                    [(run_id, b.node_id, b.pressure_mmhg, b.kind, b.label) for b in built["boundaries"]])
    con.commit()

    params = {
        "run_id": run_id, "bc_set": bc_set, "title": spec["title"],
        "inlet_pressure_mmhg": spec["inlet_pressure_mmhg"],
        "outlet_pressure_surface_mmhg": spec["outlet_pressure_surface_mmhg"],
        "outlet_pressure_deep_mmhg": spec["outlet_pressure_deep_mmhg"],
        "inlet_diameter_min_um": spec["inlet_diameter_min_um"],
        "hematocrit": H_DISCHARGE_REF,
        "n_inlets": len(inlets), "n_outlets": len(outlets),
        "crop": None if not built["crop"] else built["crop"].__dict__,
        "wall_s": round(t.seconds, 3),
    }
    report["reynolds"] = {"max": reyn["max"], "median": reyn["median"]}

    vels = np.array([velocity_mm_s(net.flow[s.segment_id], s.diameter_um) for s in built["segments"]])
    diameters = np.array([s.diameter_um for s in built["segments"]])
    report["velocity_mm_s"] = {
        "min": float(vels.min()), "median": float(np.median(vels)),
        "p95": float(np.percentile(vels, 95)), "max": float(vels.max()),
        "n_above_20_mm_s": int((vels > 20).sum()),
    }
    report["viscosity_cp"] = {
        "min": float(min(s.viscosity_cp for s in built["segments"])),
        "max": float(max(s.viscosity_cp for s in built["segments"])),
        "median": float(np.median([s.viscosity_cp for s in built["segments"]])),
    }
    # per-inlet mass balance: what enters at a Dirichlet node must leave through its segments
    bal = net.node_balance()
    report["inlet_balance"] = [
        {"node_id": b.node_id, "injected_nl_min": float(bal[net.index[b.node_id]])}
        for b in inlets]
    report["inlet_flow_sum_nl_min"] = float(sum(x["injected_nl_min"] for x in report["inlet_balance"]))
    # a prescribed venous outlet that injects flow signals an inconsistent boundary set
    backflow = [{"node_id": b.node_id, "injected_nl_min": float(bal[net.index[b.node_id]]),
                 "label": b.label}
                for b in outlets if bal[net.index[b.node_id]] > 1e-9]
    report["outlets_acting_as_inlets"] = {
        "n": len(backflow), "of": len(outlets),
        "total_nl_min": float(sum(x["injected_nl_min"] for x in backflow)),
        "examples": backflow[:5],
    }

    report["params"] = params
    return report, run_id, net, built


def sensitivity(rep_a, rep_b, run_a, run_b, con) -> dict:
    qa = store.flow_map(con, run_a)
    qb = store.flow_map(con, run_b)
    keys = sorted(set(qa) & set(qb))
    a = np.array([qa[k] for k in keys])
    b = np.array([qb[k] for k in keys])
    same_dir = float(np.mean(np.sign(a) == np.sign(b)))
    pearson = float(np.corrcoef(a, b)[0, 1])
    rank_a = np.argsort(np.argsort(-np.abs(a)))
    rank_b = np.argsort(np.argsort(-np.abs(b)))
    top_a = set(np.array(keys)[np.argsort(-np.abs(a))[:20]])
    top_b = set(np.array(keys)[np.argsort(-np.abs(b))[:20]])
    ratio = float(np.abs(b).sum() / max(np.abs(a).sum(), 1e-30))
    n_rev = int(np.sum(np.sign(a) != np.sign(b)))

    if same_dir >= 0.99:
        interp = ("Direction is essentially boundary-independent: the same inlet set and the same "
                  "tree/mesh topology fix the sign of flow on nearly every segment.")
    else:
        interp = (f"Direction is NOT boundary-independent: {n_rev} of {len(keys)} segments "
                  f"({100 * (1 - same_dir):.1f}%) reverse between the two boundary-condition sets, "
                  f"so a single run cannot support a directional claim for those segments.")
    interp += (" Magnitudes do depend on the boundary conditions: the ranking is only "
               f"rank-correlated at rho={float(np.corrcoef(rank_a, rank_b)[0, 1]):.3f} and total "
               f"|Q| scales by {ratio:.3f} even though only the outlet pressures changed.")
    return {
        "conclusion_under_test": "which segments carry the most flow, and in which direction",
        "run_a": run_a, "run_b": run_b,
        "shared_segments": len(keys),
        "n_direction_reversals": n_rev,
        "direction_agreement_fraction": same_dir,
        "flow_pearson_r": pearson,
        "spearman_rank_r": float(np.corrcoef(rank_a, rank_b)[0, 1]),
        "top20_flow_overlap": len(top_a & top_b),
        "top20_flow_overlap_fraction": len(top_a & top_b) / 20.0,
        "total_abs_flow_ratio_B_over_A": ratio,
        "max_abs_flow_A_nl_min": float(np.abs(a).max()),
        "max_abs_flow_B_nl_min": float(np.abs(b).max()),
        "interpretation": interp,
    }


def cbf_consistency(inflow_nl_min: float, box_um) -> dict:
    """Order-of-magnitude check against published mouse cortical blood flow.

    Not validation: the boundary conditions are assumed, so agreement only
    says the calculation is not off by orders of magnitude.
    """
    volume_mm3 = float(np.prod(box_um)) / 1e9
    mass_g = volume_mm3 * 1.04e-3          # 1.04 mg/mm3
    flow_ml_min = inflow_nl_min * 1e-6     # 1 nl = 1e-6 ml
    per_g = flow_ml_min / mass_g
    reference = 1.0                         # ml/g/min, mouse cortex CBF (order of magnitude)
    return {
        "box_volume_mm3": round(volume_mm3, 5),
        "tissue_mass_g": round(mass_g, 6),
        "predicted_inflow_nl_min": round(inflow_nl_min, 2),
        "predicted_ml_per_g_per_min": round(per_g, 4),
        "published_order_of_magnitude_ml_per_g_per_min": reference,
        "ratio_to_reference": round(per_g / reference, 3),
        "verdict": ("within one order of magnitude" if 0.1 <= per_g / reference <= 10
                    else "outside one order of magnitude - investigate units or boundary conditions"),
        "note": "boundary pressures are assumed, so this is a plausibility check, not a measurement",
    }


def main() -> int:
    con = store.connect(DB)
    results = {}
    nets = {}
    for name in RUNS:
        rep, run_id, net, built = run_one(con, name)
        results[name] = rep
        nets[name] = (net, built)
        c = rep["conservation"]
        print(f"[{name}] nodes={rep['n_nodes']} segs={rep['n_segments']} "
              f"inlets={rep['params']['n_inlets']} outlets={rep['params']['n_outlets']} "
              f"wall={rep['params']['wall_s']}s")
        print(f"   max |residual| = {c['max_abs_residual_nl_min']:.3e} nl/min "
              f"({c['max_residual_over_mean_segment_flow']:.2e} x mean segment flow)")
        print(f"   P range {rep['pressure_mmhg']['min']:.2f}-{rep['pressure_mmhg']['max']:.2f} mmHg, "
              f"|Q| mean {rep['flow_nl_min']['mean_abs']:.4f} nl/min, max {rep['flow_nl_min']['max']:.4f}, "
              f"Re max {rep['reynolds']['max']:.3f}")

    sens = sensitivity(results["A_depth_graded"], results["B_uniform_outlet"],
                       results["A_depth_graded"]["params"]["run_id"],
                       results["B_uniform_outlet"]["params"]["run_id"], con)

    net_row = con.execute("SELECT box_x_um, box_y_um, box_z_um FROM networks WHERE network_id=?",
                          (NETWORK_ID,)).fetchone()
    box = (net_row["box_x_um"], net_row["box_y_um"], net_row["box_z_um"])
    cbf = {name: cbf_consistency(results[name]["boundary_flux"]["inflow_nl_min"], box) for name in RUNS}

    report = {
        "runs": results,
        "sensitivity": sens,
        "cbf_consistency": cbf,
        "peak_rss_mb": round(peak_rss_mb() or -1, 1),
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
    }
    (DERIVED / "flow_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    for name in RUNS:
        bf = results[name]["boundary_flux"]
        print(f"   boundary flux: in {bf['inflow_nl_min']:.2f}, out {bf['outflow_nl_min']:.2f}, "
              f"imbalance {bf['imbalance_nl_min']:.2e} nl/min")
        print(f"   CBF check: {cbf[name]['predicted_ml_per_g_per_min']} ml/g/min "
              f"(ratio {cbf[name]['ratio_to_reference']}) -> {cbf[name]['verdict']}")
    print(json.dumps(sens, indent=2))
    con.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
