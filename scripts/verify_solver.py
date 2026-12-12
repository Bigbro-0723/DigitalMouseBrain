"""Verify the v0.2 solver against closed-form solutions before touching real data.

Run:  python scripts/verify_solver.py
Writes data/derived/solver_verification.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from refbrain.bench import Timer, peak_rss_mb  # noqa: E402
from refbrain.hemodynamics import (  # noqa: E402
    BoundaryCondition, HydraulicNetwork, SegmentSpec, conductance,
    pries_secomb_viscosity, resistance, velocity_mm_s,
)

DERIVED = ROOT / "data" / "derived"
P_IN, P_OUT = 60.0, 15.0


def seg(name, a, b, d, l):
    return SegmentSpec(segment_id=name, node_a=a, node_b=b, diameter_um=d, length_um=l)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-30)


def case_two_branch() -> dict:
    """Trunk -> junction -> two parallel branches -> common outlet.

    Analytic: R_trunk, R1, R2 known; Rp = R1 R2/(R1+R2);
              Q = dP/(R_trunk+Rp); Q1 = Q Rp/R1; Q2 = Q Rp/R2;
              P_junction = P_in - Q R_trunk.
    """
    t = seg("T", "in", "j", 12.0, 120.0)
    b1 = seg("B1", "j", "k", 8.0, 200.0)
    b2 = seg("B2", "j", "k", 5.0, 150.0)
    net = HydraulicNetwork([t, b1, b2],
                           [BoundaryCondition("in", P_IN, "assumed", "inlet"),
                            BoundaryCondition("k", P_OUT, "assumed", "outlet")])
    rep = net.solve()

    rt, r1, r2 = t.resistance_mmhg_per_nlmin, b1.resistance_mmhg_per_nlmin, b2.resistance_mmhg_per_nlmin
    rp = r1 * r2 / (r1 + r2)
    q = (P_IN - P_OUT) / (rt + rp)
    q1, q2 = q * rp / r1, q * rp / r2
    pj = P_IN - q * rt

    got = {"T": net.flow["T"], "B1": net.flow["B1"], "B2": net.flow["B2"]}
    pj_got = net.pressure[net.index["j"]]
    errs = {"Q_trunk": rel(got["T"], q), "Q_B1": rel(got["B1"], q1), "Q_B2": rel(got["B2"], q2),
            "P_junction": rel(pj_got, pj)}
    return {
        "name": "two_branch_series_parallel",
        "analytic": {"Q_trunk": q, "Q_B1": q1, "Q_B2": q2, "P_junction": pj,
                     "R_trunk": rt, "R_B1": r1, "R_B2": r2},
        "solver": {"Q_trunk": got["T"], "Q_B1": got["B1"], "Q_B2": got["B2"], "P_junction": pj_got},
        "rel_error": errs,
        "max_rel_error": max(errs.values()),
        "conservation": rep["conservation"],
        "pass": max(errs.values()) < 1e-9,
    }


def case_two_branch_parallel() -> dict:
    """Two independent branches sharing both boundary nodes (pure parallel).

    With a diameter-dependent viscosity the split follows the *conductance*
    ratio G1/G2 = (D1^4/eta1)/(D2^4/eta2), not the naive (D1/D2)^4; the test
    checks the former and records how much the viscosity law changes the
    answer compared with the naive expectation.
    """
    a = seg("P1", "hi", "lo", 9.0, 300.0)
    b = seg("P2", "hi", "lo", 4.0, 300.0)
    net = HydraulicNetwork([a, b],
                           [BoundaryCondition("hi", P_IN, "assumed", "inlet"),
                            BoundaryCondition("lo", P_OUT, "assumed", "outlet")])
    net.solve()
    qa_expected = (P_IN - P_OUT) * a.conductance
    qb_expected = (P_IN - P_OUT) * b.conductance
    errs = {"Q_P1": rel(net.flow["P1"], qa_expected), "Q_P2": rel(net.flow["P2"], qb_expected)}
    ratio_expected = a.conductance / b.conductance
    ratio_got = net.flow["P1"] / net.flow["P2"]
    errs["flow_split_ratio"] = rel(ratio_got, ratio_expected)
    naive = (9.0 / 4.0) ** 4
    return {
        "name": "two_branch_pure_parallel",
        "analytic": {"Q_P1": qa_expected, "Q_P2": qb_expected,
                     "split_ratio_with_viscosity": ratio_expected,
                     "split_ratio_naive_d4": naive},
        "solver": {"Q_P1": net.flow["P1"], "Q_P2": net.flow["P2"], "split_ratio": ratio_got},
        "viscosity_cp": {"P1_9um": a.viscosity_cp, "P2_4um": b.viscosity_cp},
        "note": (f"the viscosity law changes the split from {naive:.1f} (pure D^4) to "
                 f"{ratio_expected:.2f}; eta(9um)={a.viscosity_cp:.2f} cP vs eta(4um)={b.viscosity_cp:.2f} cP"),
        "rel_error": errs,
        "max_rel_error": max(errs.values()),
        "pass": max(errs.values()) < 1e-9,
    }


def case_three_generation_tree() -> dict:
    """Symmetric binary tree, 3 generations, solved by hand with series/parallel reduction."""
    specs = [
        seg("t0", "n0", "n1", 14.0, 100.0),
        seg("a1", "n1", "n2", 9.0, 120.0), seg("b1", "n1", "n3", 9.0, 120.0),
        seg("a2", "n2", "n4", 6.0, 90.0), seg("b2", "n2", "n5", 6.0, 90.0),
        seg("c2", "n3", "n6", 6.0, 90.0), seg("d2", "n3", "n7", 6.0, 90.0),
    ]
    bcs = [BoundaryCondition("n0", P_IN, "assumed", "inlet")] + \
          [BoundaryCondition(f"n{i}", P_OUT, "assumed", "outlet") for i in (4, 5, 6, 7)]
    net = HydraulicNetwork(specs, bcs)
    net.solve()

    R = {s.segment_id: s.resistance_mmhg_per_nlmin for s in specs}
    R_leaf_par = 1.0 / (2.0 / R["a2"])            # two leaves under n2
    R_branch = R["a1"] + R_leaf_par
    R_all_par = 1.0 / (2.0 / R_branch)            # symmetric halves under n1
    R_total = R["t0"] + R_all_par
    q_total = (P_IN - P_OUT) / R_total
    q_leaf = q_total / 4.0
    q_trunk = net.flow["t0"]
    errs = {"Q_trunk": rel(q_trunk, q_total),
            "Q_leaf_mean": rel(np.mean([net.flow[k] for k in ("a2", "b2", "c2", "d2")]), q_leaf),
            "leaf_symmetry": float(np.ptp([net.flow[k] for k in ("a2", "b2", "c2", "d2")]) / q_leaf)}
    return {
        "name": "three_generation_symmetric_tree",
        "analytic": {"Q_trunk": q_total, "Q_leaf": q_leaf, "R_total": R_total},
        "solver": {"Q_trunk": q_trunk, "Q_leaf": [net.flow[k] for k in ("a2", "b2", "c2", "d2")],
                   "R_total_implied": (P_IN - P_OUT) / q_trunk},
        "rel_error": errs,
        "max_rel_error": max(errs["Q_trunk"], errs["Q_leaf_mean"]),
        "conservation": net.conservation(),
        "pass": max(errs["Q_trunk"], errs["Q_leaf_mean"]) < 1e-9 and errs["leaf_symmetry"] < 1e-9,
    }


def case_viscosity_reference() -> dict:
    """Behaviour of the Pries-Secomb implementation, checked against the paper.

    The law is transcribed from Secomb's own `viscor.cpp`, so this case checks
    *behaviour*, not an independent measurement:
      - eta falls with diameter over 6-50 um (the Fahraeus-Lindqvist effect);
      - eta(10 um) and eta(100 um) sit in the published range for HD=0.45;
      - eta diverges as D -> W (=1.1 um), which is why the law must not be
        extrapolated below its validity limit.  The network's 4 um segments sit
        at that limit and are flagged in docs/FLOW_MODEL.md.
    """
    ds = [4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0, 30.0, 50.0, 100.0]
    eta = [pries_secomb_viscosity(d) for d in ds]
    falling = [pries_secomb_viscosity(d) for d in (6.0, 8.0, 10.0, 20.0, 30.0, 50.0)]
    checks = {
        "all_positive": all(e > 1.0 for e in eta),
        "monotone_falling_6_to_50um": all(b < a for a, b in zip(falling, falling[1:])),
        "eta_10um_in_4_8cP": 4.0 <= pries_secomb_viscosity(10.0) <= 8.0,
        "eta_100um_in_2_3_5cP": 2.0 <= pries_secomb_viscosity(100.0) <= 3.5,
        "diverges_near_wall_limit": pries_secomb_viscosity(1.5) > 20 * pries_secomb_viscosity(100.0),
    }
    return {"name": "pries_secomb_viscosity_behaviour", "diameters_um": ds, "viscosity_cp": eta,
            "checks": checks, "pass": all(checks.values())}


def case_units_and_resistance() -> dict:
    """Check the Poiseuille constant against an independent SI calculation."""
    d_um, l_um, eta = 10.0, 100.0, 2.0
    r_model = resistance(d_um, l_um, eta)
    d_m, l_m = d_um * 1e-6, l_um * 1e-6
    eta_pas = eta * 1e-3
    q_si = np.pi * d_m ** 4 * (1.0 * 133.322) / (128 * eta_pas * l_m)   # m3/s for 1 mmHg
    q_nlmin = q_si * 1e12 * 60.0                                        # 1 m3 = 1e12 nl
    r_si = 1.0 / q_nlmin
    return {"name": "poiseuille_constant",
            "resistance_model": r_model, "resistance_si_derived": r_si,
            "rel_error": rel(r_model, r_si),
            "pass": rel(r_model, r_si) < 5e-4}


def case_physiological_anchor() -> dict:
    """A single 5 um capillary must give published-order flow and velocity.

    D = 5 um, L = 100 um, dP = 5 mmHg, eta(5 um) = 13.21 cP
      Q  ~ 0.47 nl/min      (capillary RBC/plasma flow is of order 0.1-1 nl/min)
      v  ~ 0.40 mm/s        (mouse capillary velocity is of order 0.3-1 mm/s)
    This is an order-of-magnitude anchor, not a measurement.
    """
    d, l, dp = 5.0, 100.0, 5.0
    eta = pries_secomb_viscosity(d)
    q = conductance(d, l, eta) * dp
    v = velocity_mm_s(q, d)
    return {"name": "physiological_anchor_single_capillary",
            "diameter_um": d, "length_um": l, "dp_mmhg": dp, "viscosity_cp": round(eta, 3),
            "flow_nl_min": q, "velocity_mm_s": v,
            "expected": {"flow_nl_min_range": [0.05, 2.0], "velocity_mm_s_range": [0.1, 2.0]},
            "pass": 0.05 <= q <= 2.0 and 0.1 <= v <= 2.0}


def main() -> int:
    cases = [case_units_and_resistance(), case_physiological_anchor(), case_viscosity_reference(),
             case_two_branch_parallel(),
             case_two_branch(), case_three_generation_tree()]
    report = {
        "cases": cases,
        "all_pass": all(c["pass"] for c in cases),
        "peak_rss_mb": round(peak_rss_mb() or -1, 1),
    }
    DERIVED.mkdir(parents=True, exist_ok=True)
    (DERIVED / "solver_verification.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    for c in cases:
        err = c.get("max_rel_error")
        print(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['name']}"
              + (f"  max rel err = {err:.3e}" if err is not None else ""))
    visc_case = next(c for c in cases if c["name"] == "pries_secomb_viscosity_behaviour")
    print("   viscosity cP:", [f"{d:g}um:{e:.2f}" for d, e in zip(visc_case["diameters_um"], visc_case["viscosity_cp"])])
    anchor = next(c for c in cases if c["name"] == "physiological_anchor_single_capillary")
    print(f"   anchor 5um capillary: Q={anchor['flow_nl_min']:.3f} nl/min, v={anchor['velocity_mm_s']:.3f} mm/s")
    print(f"\nall_pass = {report['all_pass']}")
    return 0 if report["all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())


