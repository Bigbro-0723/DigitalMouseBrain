"""Build hydraulic networks from the v0.1 store, with explicit boundary conditions.

Nothing here invents data: every Dirichlet pressure is tagged ``assumed`` and
every cut face created by cropping is tagged separately from an anatomical
terminal node, so a reader can tell 15 mmHg at a real vessel end from 15 mmHg
at an arbitrary cut plane.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import store
from .hemodynamics import BoundaryCondition, SegmentSpec


@dataclass
class CropInfo:
    kept_segments: int
    dropped_segments: int
    dropped_components: int
    max_segment_mid_z_um: float
    new_cut_nodes: int


def _components(segments: list[dict]) -> dict[str, str]:
    parent: dict[str, str] = {}

    def find(x: str) -> str:
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: str, b: str) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for s in segments:
        union(s["node_a"], s["node_b"])
    return {n: find(n) for n in parent}


def load_segments(con, network_id: str) -> tuple[list[dict], dict[str, dict]]:
    segments = [dict(r) for r in con.execute(
        "SELECT segment_id, node_a, node_b, diameter_um, length_um FROM vessels WHERE network_id=? ORDER BY seg_key",
        (network_id,))]
    nodes = {r["node_id"]: dict(r) for r in con.execute(
        "SELECT node_id, x_um, y_um, z_um, degree FROM vessel_nodes WHERE network_id=?", (network_id,))}
    return segments, nodes


def keep_main_component(segments: list[dict]) -> tuple[list[dict], int]:
    """Drop disconnected fragments: a fragment has no path to any other node,
    so it cannot carry an inlet-to-outlet flow and would only pollute the
    conservation residual with trivially zero balances."""
    comp = _components(segments)
    sizes: dict[str, int] = {}
    for s in segments:
        sizes[comp[s["node_a"]]] = sizes.get(comp[s["node_a"]], 0) + 1
    main = max(sizes, key=sizes.get)
    kept = [s for s in segments if comp[s["node_a"]] == main]
    return kept, len(sizes) - 1


def crop_by_depth(segments: list[dict], nodes: dict[str, dict], max_mid_z_um: float):
    kept = [s for s in segments
            if 0.5 * (nodes[s["node_a"]]["z_um"] + nodes[s["node_b"]]["z_um"]) <= max_mid_z_um]
    return kept


def _degrees(segments: list[dict]) -> dict[str, int]:
    deg: dict[str, int] = {}
    for s in segments:
        deg[s["node_a"]] = deg.get(s["node_a"], 0) + 1
        deg[s["node_b"]] = deg.get(s["node_b"], 0) + 1
    return deg


def terminals(segments: list[dict]) -> list[str]:
    deg = _degrees(segments)
    return sorted(n for n, d in deg.items() if d == 1)


def _incident_diameter(segments: list[dict]) -> dict[str, float]:
    out: dict[str, float] = {}
    for s in segments:
        for n in (s["node_a"], s["node_b"]):
            out[n] = max(out.get(n, 0.0), s["diameter_um"])
    return out


# --------------------------------------------------------------- boundary sets
BC_SETS = {
    "A_depth_graded": {
        "title": "A: arteriolar inlets at the surface, depth-graded venous outlets",
        "inlet_pressure_mmhg": 60.0,
        "outlet_pressure_surface_mmhg": 25.0,
        "outlet_pressure_deep_mmhg": 15.0,
        "inlet_diameter_min_um": 10.0,
        "inlet_surface_z_um": 120.0,
        "surface_band_z_um": 250.0,
        "rationale": ("pial arteriole pressure of a mouse cortex block is of order 60 mmHg; "
                      "venous pressure of order 10-15 mmHg. Values are literature-anchored "
                      "assumptions, NOT measured in this preparation."),
    },
    "B_uniform_outlet": {
        "title": "B: same inlets, all outlets at a single 10 mmHg venous pressure",
        "inlet_pressure_mmhg": 60.0,
        "outlet_pressure_surface_mmhg": 10.0,
        "outlet_pressure_deep_mmhg": 10.0,
        "inlet_diameter_min_um": 10.0,
        "inlet_surface_z_um": 120.0,
        "surface_band_z_um": 250.0,
        "rationale": ("identical inlets, outlets flattened to one venous pressure: isolates how much "
                      "of the predicted flow pattern is controlled by the outlet distribution."),
    },
}


def assign_boundaries(segments: list[dict], nodes: dict[str, dict], spec: dict,
                      all_original_terminals: set[str]) -> list[BoundaryCondition]:
    term = terminals(segments)
    incident = _incident_diameter(segments)
    bcs: list[BoundaryCondition] = []
    for n in term:
        z = nodes[n]["z_um"]
        is_inlet = (incident[n] >= spec["inlet_diameter_min_um"] and z <= spec["inlet_surface_z_um"])
        if is_inlet:
            p, label, kind = spec["inlet_pressure_mmhg"], "arteriolar inlet (large surface terminal)", "assumed"
        else:
            if z <= spec["surface_band_z_um"]:
                p, label = spec["outlet_pressure_surface_mmhg"], "venous outlet, superficial band"
            else:
                p, label = spec["outlet_pressure_deep_mmhg"], "venous outlet, deep band"
            kind = "assumed"
        if n not in all_original_terminals:
            label += " [CUT FACE - artefact of cropping]"
        bcs.append(BoundaryCondition(node_id=n, pressure_mmhg=p, kind=kind, label=label))
    if not any(b.pressure_mmhg == spec["inlet_pressure_mmhg"] for b in bcs):
        raise ValueError("no inlet node was selected: check inlet_diameter_min_um / inlet_surface_z_um")
    return bcs


def build(con, network_id: str, bc_set: str, crop_depth_um: float | None = None) -> dict:
    spec = BC_SETS[bc_set]
    segments_raw, nodes = load_segments(con, network_id)
    all_original = set(terminals(segments_raw))

    kept, dropped_components = keep_main_component(segments_raw)
    dropped_segments = len(segments_raw) - len(kept)

    crop = None
    if crop_depth_um is not None:
        cropped = crop_by_depth(kept, nodes, crop_depth_um)
        new_cut = len(set(terminals(cropped)) - all_original)
        crop = CropInfo(
            kept_segments=len(cropped), dropped_segments=len(kept) - len(cropped),
            dropped_components=dropped_components,
            max_segment_mid_z_um=float(crop_depth_um), new_cut_nodes=new_cut,
        )
        kept = cropped
    elif dropped_components:
        crop = CropInfo(kept_segments=len(kept), dropped_segments=dropped_segments,
                        dropped_components=dropped_components,
                        max_segment_mid_z_um=float(max(n["z_um"] for n in nodes.values())),
                        new_cut_nodes=0)

    bcs = assign_boundaries(kept, nodes, spec, all_original)
    seg_specs = [SegmentSpec(segment_id=s["segment_id"], node_a=s["node_a"], node_b=s["node_b"],
                             diameter_um=s["diameter_um"], length_um=s["length_um"]) for s in kept]
    return {"segments": seg_specs, "boundaries": bcs, "spec": spec, "bc_set": bc_set,
            "crop": crop, "network_id": network_id, "nodes": nodes}
