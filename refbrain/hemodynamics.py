"""Steady-state blood flow on the v0.1 vascular network (v0.2).

Model
-----
Steady, laminar, fully developed flow in a rigid cylindrical segment of
diameter D and length L.  For a Newtonian fluid this is Hagen-Poiseuille:

    Q = pi D^4 dP / (128 eta L)

Whole blood is treated as a *homogeneous* fluid whose apparent viscosity
eta(D, HD) follows the in-vivo law of Pries, Secomb, Gessner, Sperandio,
Gross & Gaehtgens (Circ Res 75:904-915, 1994), transcribed from the
authoritative implementation shipped with Secomb's NetFlowV2 (`viscor.cpp`).
Discharge hematocrit HD is uniform and fixed, so eta is a per-segment
constant and the system is LINEAR in the nodal pressures.  Phase separation
at bifurcations and flow-dependent hematocrit are NOT modelled (see
docs/FLOW_MODEL.md).

Units (all explicit, no implicit conversions)
---------------------------------------------
    length, diameter, radius   um
    pressure                   mmHg
    flow                       nl/min
    viscosity                  cP  (= mPa s)

With those units the Poiseuille relation becomes

    Q[nl/min] = K * dP[mmHg] * D^4[um] / (eta[cP] * L[um]),   K = 0.19635
    R[mmHg per nl/min] = eta * L / (K * D^4)

Derivation (kept here because a factor-of-1000 slip is easy to make):
    Q[m3/s] = pi D^4 dP / (128 eta L)                      (all SI)
    D[um] -> m: 1e-6, so D^4 -> 1e-24
    dP[mmHg] -> Pa: 133.322
    eta[cP] -> Pa s: 1e-3
    L[um] -> m: 1e-6
    Q[m3/s] = pi * 133.322 * 1e-24 / (128 * 1e-3 * 1e-6) * D^4 dP / (eta L)
            = 3.2725e-15 * D^4 dP / (eta L)
    1 m3 = 1e12 nL  (1 nL = 1e-12 m3), and 60 s/min:
    Q[nl/min] = 3.2725e-15 * 1e12 * 60 = 0.19635 * D^4 dP / (eta L)

Physiological anchor: D=5 um, L=100 um, dP=5 mmHg, eta(5um)=13.2 cP gives
Q = 0.465 nL/min and v = 0.40 mm/s, both in the published capillary range.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

# ---------------------------------------------------------------- constants
K_POISEUILLE = 0.19635         # 1/(R in mmHg per nl/min) * eta*L/D^4, see module docstring
ETA_PLASMA_CP = 1.0466         # Secomb RheolParams.dat `vplas`
W_UM = 1.1                     # Secomb RheolParams.dat `optw` (in-vivo lubrication offset)
H_DISCHARGE_REF = 0.45         # reference discharge hematocrit of the law
_MCV_CORR = 1.0                # dcorr = d * mcvcorr; mcv = 55 fl (dataset default)

# Pries 1994 parameters, Secomb RheolParams.dat
_CPAR = (0.80, -0.075, -11.0, 12.0)
_VISCPAR = (6.0, -0.085, 3.2, -2.44, -0.06, 0.645)


def pries_secomb_viscosity(diameter_um, hematocrit: float = H_DISCHARGE_REF,
                           plasma_cp: float = ETA_PLASMA_CP) -> float:
    """Apparent viscosity of blood in a vessel of the given diameter [cP].

    Direct translation of Secomb NetFlowV2 `viscor.cpp` (Pries et al. 1994,
    diameter corrected for MCV differences; correction factor 1 for 55 fl).
    """
    d = float(diameter_um) * _MCV_CORR
    if d <= W_UM:
        raise ValueError(f"diameter {diameter_um} um is below the validity limit of the law ({W_UM} um)")
    c = ((_CPAR[0] + np.exp(_CPAR[1] * d)) * (-1.0 + 1.0 / (1.0 + 10.0 ** _CPAR[2] * d ** _CPAR[3]))
         + 1.0 / (1.0 + 10.0 ** _CPAR[2] * d ** _CPAR[3]))
    eta45 = (_VISCPAR[0] * np.exp(_VISCPAR[1] * d) + _VISCPAR[2]
             + _VISCPAR[3] * np.exp(_VISCPAR[4] * d ** _VISCPAR[5]))
    hdfac = ((1.0 - hematocrit) ** c - 1.0) / ((1.0 - H_DISCHARGE_REF) ** c - 1.0)
    squeeze = (d / (d - W_UM)) ** 2
    return float((1.0 + (eta45 - 1.0) * hdfac * squeeze) * squeeze * plasma_cp)


def resistance(diameter_um: float, length_um: float, viscosity_cp: float) -> float:
    """Hydraulic resistance in mmHg/(nl/min)."""
    if diameter_um <= 0 or length_um <= 0:
        raise ValueError("diameter and length must be positive")
    return viscosity_cp * length_um / (K_POISEUILLE * diameter_um ** 4)

def conductance(diameter_um: float, length_um: float, viscosity_cp: float) -> float:
    return 1.0 / resistance(diameter_um, length_um, viscosity_cp)


# ------------------------------------------------------------------- network
@dataclass
class SegmentSpec:
    segment_id: str
    node_a: str
    node_b: str
    diameter_um: float
    length_um: float
    viscosity_cp: float = 0.0
    conductance: float = field(default=0.0)

    def __post_init__(self):
        if not self.viscosity_cp:
            self.viscosity_cp = pries_secomb_viscosity(self.diameter_um)
        self.conductance = conductance(self.diameter_um, self.length_um, self.viscosity_cp)

    @property
    def resistance_mmhg_per_nlmin(self) -> float:
        return 1.0 / self.conductance


@dataclass
class BoundaryCondition:
    """Dirichlet pressure at a terminal node.

    ``kind`` is 'measured' or 'assumed'; v0.2 has no measured boundary value,
    so every BC carries provenance that is written into the run record.
    """
    node_id: str
    pressure_mmhg: float
    kind: str
    label: str = ""


class HydraulicNetwork:
    """Linear pressure-driven network with Dirichlet boundary conditions."""

    def __init__(self, segments: list[SegmentSpec], boundaries: list[BoundaryCondition]):
        if not boundaries:
            raise ValueError("at least one pressure boundary condition is required")
        self.segments = segments
        self.boundaries = boundaries
        self.node_ids = sorted({s.node_a for s in segments} | {s.node_b for s in segments})
        self.index = {n: i for i, n in enumerate(self.node_ids)}
        unknown = [b.node_id for b in boundaries]
        missing = [n for n in unknown if n not in self.index]
        if missing:
            raise ValueError(f"boundary nodes not present in the network: {missing[:5]}")
        self.pressure: np.ndarray | None = None
        self.flow: dict[str, float] = {}

    # ---- assembly / solve
    def _assemble(self):
        n = len(self.node_ids)
        rows, cols, vals = [], [], []
        diag = np.zeros(n)
        for s in self.segments:
            i, j = self.index[s.node_a], self.index[s.node_b]
            g = s.conductance
            diag[i] += g
            diag[j] += g
            rows += [i, j, i, j]
            cols += [i, j, j, i]
            vals += [g, g, -g, -g]
        self._rows, self._cols, self._vals = rows, cols, vals
        self._diag = diag

    def solve(self) -> dict:
        self._assemble()
        n = len(self.node_ids)
        fixed = {self.index[b.node_id]: b.pressure_mmhg for b in self.boundaries}
        free = [i for i in range(n) if i not in fixed]
        fmap = {g: k for k, g in enumerate(free)}

        A = np.zeros((len(free), len(free)))
        b = np.zeros(len(free))
        for i, j, v in zip(self._rows, self._cols, self._vals):
            if i in fmap:
                if j in fmap:
                    A[fmap[i], fmap[j]] += v
                else:
                    b[fmap[i]] -= v * fixed[j]
        for g, p in fixed.items():
            if g in fmap:               # unreachable: fixed nodes are excluded
                A[fmap[g], fmap[g]] += 1.0
                b[fmap[g]] = p

        pressure = np.zeros(n)
        for g, p in fixed.items():
            pressure[g] = p
        if free:
            pressure[free] = np.linalg.solve(A, b)
        self.pressure = pressure

        flow = {}
        for s in self.segments:
            q = s.conductance * (pressure[self.index[s.node_a]] - pressure[self.index[s.node_b]])
            flow[s.segment_id] = float(q)
        self.flow = flow
        self._A, self._b, self._free, self._fixed = A, b, free, fixed
        return self.report()

    # ---- diagnostics
    def node_balance(self) -> np.ndarray:
        """Net outflow (nl/min) at every node: sum of Q leaving through segments."""
        out = np.zeros(len(self.node_ids))
        for s in self.segments:
            q = self.flow[s.segment_id]
            out[self.index[s.node_a]] += q
            out[self.index[s.node_b]] -= q
        return out

    def conservation(self) -> dict:
        """Interior-node mass balance residual.

        A node is interior when no Dirichlet pressure is applied to it.
        """
        fixed = {self.index[b.node_id] for b in self.boundaries}
        bal = self.node_balance()
        interior = [i for i in range(len(self.node_ids)) if i not in fixed]
        res = np.abs(bal[interior])
        qscale = np.array([abs(self.flow[s.segment_id]) for s in self.segments]).mean()
        return {
            "n_interior_nodes": len(interior),
            "max_abs_residual_nl_min": float(res.max()) if len(res) else 0.0,
            "mean_abs_residual_nl_min": float(res.mean()) if len(res) else 0.0,
            "max_residual_over_mean_segment_flow": float(res.max() / qscale) if len(res) and qscale else 0.0,
            "sum_signed_residual_nl_min": float(bal[interior].sum()) if len(interior) else 0.0,
            "mean_segment_flow_nl_min": float(qscale),
        }

    def report(self) -> dict:
        q = np.array([self.flow[s.segment_id] for s in self.segments])
        p = self.pressure
        return {
            "n_nodes": len(self.node_ids),
            "n_segments": len(self.segments),
            "pressure_mmhg": {"min": float(p.min()), "max": float(p.max()),
                              "mean": float(p.mean())},
            "flow_nl_min": {
                "min": float(q.min()), "max": float(q.max()),
                "mean_abs": float(np.abs(q).mean()),
                "total_inlet": float(self.total_inlet_flow()),
                "n_reversed_against_geometry": int((q < 0).sum()),
            },
            "conservation": self.conservation(),
            "boundary_flux": self.boundary_flux(),
            "boundary_conditions": [
                {"node_id": b.node_id, "pressure_mmhg": b.pressure_mmhg,
                 "kind": b.kind, "label": b.label} for b in self.boundaries],
        }

    def boundary_flux(self) -> dict:
        """Total flow injected at and drained from the Dirichlet nodes [nl/min].

        With ``bal[i] = sum of Q leaving node i through its segments``, a
        boundary node with ``bal > 0`` injects flow into the network and one
        with ``bal < 0`` drains it.  Injection must equal drainage for the
        whole domain; the two numbers are reported separately rather than
        assumed equal.
        """
        bal = self.node_balance()
        inflow = 0.0
        outflow = 0.0
        for b in self.boundaries:
            v = bal[self.index[b.node_id]]
            if v > 0:
                inflow += v
            else:
                outflow += -v
        return {"inflow_nl_min": float(inflow), "outflow_nl_min": float(outflow),
                "imbalance_nl_min": float(inflow - outflow),
                "imbalance_over_inflow": float(abs(inflow - outflow) / inflow) if inflow else 0.0}

    def total_inlet_flow(self) -> float:
        return self.boundary_flux()["inflow_nl_min"]

    def reynolds(self, hematocrit: float = H_DISCHARGE_REF) -> dict:
        """Segment Reynolds numbers, to check the laminar/Stokes assumption.

        Re = rho v D / eta with rho = 1.05 g/cm3 = 1050 kg/m3 (SI), v in m/s,
        D in m, eta in Pa s.
        """
        rho_kg_m3 = 1050.0
        out = {}
        for s in self.segments:
            v_m_s = velocity_mm_s(self.flow[s.segment_id], s.diameter_um) * 1e-3
            out[s.segment_id] = rho_kg_m3 * v_m_s * (s.diameter_um * 1e-6) / (s.viscosity_cp * 1e-3)
        vals = np.array(list(out.values()))
        return {"max": float(vals.max()), "median": float(np.median(vals)), "per_segment": out}


def velocity_mm_s(flow_nl_min: float, diameter_um: float) -> float:
    """Mean cross-sectional velocity [mm/s] from a volume flow [nl/min].

    1 nl = 1e-12 m3 = 1e-3 mm3, so Q[mm3/s] = Q[nl/min] * 1e-3 / 60.
    """
    q_mm3_s = abs(flow_nl_min) * 1e-3 / 60.0
    area_mm2 = np.pi * (diameter_um / 2000.0) ** 2
    return float(q_mm3_s / area_mm2)
