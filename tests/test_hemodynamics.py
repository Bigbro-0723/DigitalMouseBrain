import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from refbrain.hemodynamics import (  # noqa: E402
    BoundaryCondition, HydraulicNetwork, SegmentSpec, conductance, pries_secomb_viscosity,
    resistance, velocity_mm_s,
)

DB = ROOT / "data" / "derived" / "refbrain.sqlite"


def seg(name, a, b, d, l):
    return SegmentSpec(segment_id=name, node_a=a, node_b=b, diameter_um=d, length_um=l)


class UnitConstantTests(unittest.TestCase):
    def test_poiseuille_constant_matches_si(self):
        r_model = resistance(10.0, 100.0, 2.0)
        q_si = np.pi * (10e-6) ** 4 * 133.322 / (128 * 2e-3 * 100e-6)
        r_si = 1.0 / (q_si * 1e12 * 60.0)      # 1 m3 = 1e12 nl
        self.assertAlmostEqual(r_model / r_si, 1.0, places=3)

    def test_physiological_anchor(self):
        d, l, dp = 5.0, 100.0, 5.0
        eta = pries_secomb_viscosity(d)
        q = conductance(d, l, eta) * dp
        v = velocity_mm_s(q, d)
        self.assertTrue(0.05 <= q <= 2.0, f"capillary flow {q} nl/min outside published range")
        self.assertTrue(0.1 <= v <= 2.0, f"capillary velocity {v} mm/s outside published range")

    def test_viscosity_falls_with_diameter(self):
        vals = [pries_secomb_viscosity(d) for d in (6, 8, 10, 20, 30, 50)]
        self.assertTrue(all(b < a for a, b in zip(vals, vals[1:])))


class AnalyticNetworkTests(unittest.TestCase):
    def test_two_branch_split_follows_conductance(self):
        a = seg("P1", "hi", "lo", 9.0, 300.0)
        b = seg("P2", "hi", "lo", 4.0, 300.0)
        net = HydraulicNetwork([a, b], [BoundaryCondition("hi", 60.0, "assumed"),
                                        BoundaryCondition("lo", 15.0, "assumed")])
        net.solve()
        self.assertAlmostEqual(net.flow["P1"] / net.flow["P2"], a.conductance / b.conductance, places=10)
        self.assertAlmostEqual(net.flow["P1"], 45.0 * a.conductance, places=10)

    def test_series_parallel_pressure_and_flows(self):
        t = seg("T", "in", "j", 12.0, 120.0)
        b1 = seg("B1", "j", "k", 8.0, 200.0)
        b2 = seg("B2", "j", "k", 5.0, 150.0)
        net = HydraulicNetwork([t, b1, b2], [BoundaryCondition("in", 60.0, "assumed"),
                                             BoundaryCondition("k", 15.0, "assumed")])
        net.solve()
        rp = 1.0 / (1.0 / b1.resistance_mmhg_per_nlmin + 1.0 / b2.resistance_mmhg_per_nlmin)
        q = 45.0 / (t.resistance_mmhg_per_nlmin + rp)
        self.assertAlmostEqual(net.flow["T"], q, places=9)
        self.assertAlmostEqual(net.flow["B1"], q * rp / b1.resistance_mmhg_per_nlmin, places=9)
        self.assertAlmostEqual(net.pressure[net.index["j"]], 60.0 - q * t.resistance_mmhg_per_nlmin, places=9)

    def test_global_balance_and_interior_conservation(self):
        specs = [seg("t0", "n0", "n1", 14.0, 100.0),
                 seg("a1", "n1", "n2", 9.0, 120.0), seg("b1", "n1", "n3", 9.0, 120.0),
                 seg("a2", "n2", "n4", 6.0, 90.0), seg("b2", "n2", "n5", 6.0, 90.0),
                 seg("c2", "n3", "n6", 6.0, 90.0), seg("d2", "n3", "n7", 6.0, 90.0)]
        bcs = [BoundaryCondition("n0", 60.0, "assumed")] + \
              [BoundaryCondition(f"n{i}", 15.0, "assumed") for i in (4, 5, 6, 7)]
        net = HydraulicNetwork(specs, bcs)
        net.solve()
        flux = net.boundary_flux()
        self.assertAlmostEqual(flux["inflow_nl_min"], flux["outflow_nl_min"], places=9)
        self.assertLess(net.conservation()["max_abs_residual_nl_min"], 1e-9)

    def test_missing_boundary_path_raises(self):
        with self.assertRaises(ValueError):
            HydraulicNetwork([seg("S", "a", "b", 5.0, 10.0)], [BoundaryCondition("zz", 10.0, "assumed")])


@unittest.skipUnless(DB.exists(), "store not built")
class StoredFlowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from refbrain import store
        cls.store = store
        cls.con = store.connect(DB)

    def test_two_runs_present_and_attached_to_v1_segments(self):
        runs = self.store.flow_runs(self.con)
        self.assertEqual(len(runs), 2)
        for run in runs:
            n = self.con.execute("SELECT COUNT(*) c FROM flow_results WHERE run_id=?", (run["run_id"],)).fetchone()["c"]
            self.assertGreater(n, 4000)

    def test_every_flow_row_references_an_existing_segment(self):
        orphan = self.con.execute(
            "SELECT COUNT(*) c FROM flow_results f LEFT JOIN vessels v ON v.segment_id=f.segment_id "
            "WHERE v.segment_id IS NULL").fetchone()["c"]
        self.assertEqual(orphan, 0)

    def test_conservation_and_plausibility(self):
        for run in self.store.flow_runs(self.con):
            self.assertLess(run["max_residual_over_mean_flow"], 1e-8)
            self.assertGreater(run["total_inflow_nl_min"], 0)
            volume_mm3 = 610 * 610 * 660 / 1e9
            cbf = run["total_inflow_nl_min"] * 1e-6 / (volume_mm3 * 1.04e-3)
            self.assertTrue(0.05 < cbf < 10.0, f"CBF {cbf} ml/g/min implausible")

    def test_boundary_provenance_is_recorded(self):
        for run in self.store.flow_runs(self.con):
            bs = self.store.flow_run(self.con, run["run_id"])["boundaries"]
            self.assertGreater(len(bs), 100)
            self.assertTrue(all(b["kind"] == "assumed" for b in bs),
                            "v0.2 has no measured boundary condition; all must be tagged assumed")

    def test_direction_field_matches_flow_sign(self):
        bad = self.con.execute(
            "SELECT COUNT(*) c FROM flow_results WHERE (flow_nl_min >= 0 AND direction != 1) "
            "OR (flow_nl_min < 0 AND direction != -1)").fetchone()["c"]
        self.assertEqual(bad, 0)

    def test_flow_lookup_for_one_segment(self):
        rows = self.store.flow_for_segment(self.con, "RB:VES:BOAS2014-AMIRA:1")
        self.assertEqual(len(rows), 2)
        self.assertTrue(all(r["status"] == "simulated" for r in rows))


if __name__ == "__main__":
    unittest.main()
