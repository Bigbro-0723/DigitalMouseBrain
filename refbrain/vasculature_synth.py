"""Inferred whole-brain vasculature scaffold.

WHAT THIS IS
------------
A generative *skeleton*, not an image.  For every CCF region large enough to
hold one, a bifurcating arterial tree is grown from a point on the region
surface down to capillary calibre, and a mirrored venous tree is grown beside
it.  Nothing about the topology was measured: whole-brain capillary geometry
has never been imaged in any animal.

WHAT IS MEASURED
----------------
Every number in ``MEASURED`` is a statistic of the one real vascular block this
project has (``RB:VNW:BOAS2014-AMIRA``, 610x610x660 um, 4870 segments).  Only
that block has imaged geometry.

WHAT IS DERIVED
---------------
``DERIVED`` values are computed here from measured statistics plus textbook
relations, so a reader can re-derive them:

* parallel capillary paths per mm^3 -- from the measured segment density, the
  measured segment length and the measured diameter, assuming ~20 segments in
  series along one path (cytometric rule of thumb, documented in the note);
* Murray inlet diameter -- ``D_in = d_cap * n_leaf**(1/3)``;
* hydraulic resistance of the tree -- series/parallel sum of
  ``eta(D) * L / (K * D**4)`` with Pries-Secomb viscosity;
* flow carried by the tree and its coverage fraction of regional CBF.

WHAT IS ASSUMED
---------------
Every free parameter in ``ASSUMED``: branch angles, tortuosity, capillary
diameter floor, branching length schedule, regional CBF, haematocrit.  Each
generated segment carries ``status`` = ``inferred`` and the free parameters are
listed in the rendered page so nothing looks measured that is not.

PIPELINE
--------
region voxels -> equivalent-sphere radius -> surface entry point (Halton) ->
``n_leaf`` leaves, splitting counts in half -> diameters by Murray cube law
from the inlet down -> lengths scaled so the path spans the region -> hydraulic
resistance backwards -> per-segment flow, velocity, Reynolds.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

# ---------------------------------------------------------------- calibration
# Statistics of the measured SSp block (RB:VNW:BOAS2014-AMIRA). observed.
MEASURED = {
    "diameter_median_um": 6.12,
    "diameter_p05_um": 4.02,
    "diameter_p25_um": 5.42,
    "diameter_p75_um": 7.09,
    "diameter_p95_um": 12.28,
    "diameter_max_um": 31.94,
    "capillary_fraction": 0.454,
    "n_segments": 4870,
    "block_um": [610.0, 610.0, 660.0],
    "segments_per_mm3": 4870 / (0.61 * 0.61 * 0.66),
    "segment_length_median_um": 33.4,
    "total_length_um": 208_000.0,
    "terminal_fraction": 0.042,
}

# Derived here from the numbers above.  Re-derivable, so listed explicitly.
_SEGMENTS_IN_SERIES = 20.0     # assumption, see note
_D_CAP = MEASURED["diameter_median_um"]

# Free parameters. Never presented as measured.
ASSUMED = {
    "capillary_length_um": MEASURED["segment_length_median_um"],
    "branch_angle_mean_rad": 0.55,
    "branch_angle_sd_rad": 0.28,
    "tortuosity_sigma": 0.22,
    "path_to_radius_ratio": 1.4,          # arterial path length / region radius
    "trunk_length_fraction": 0.35,        # trunk length / region radius
    "haematocrit": 0.45,
    "venous_dilation_diameter": 1.09,     # d_vein / d_artery, area ratio 1.19
    "venous_dilation_flow": 1.15,         # veins also drain the surface
    "capillary_pressure_mmhg": 25.0,      # mid-capillary pressure; sets dP to inlet
    "outlet_pressure_mmhg": 5.0,          # venous outlet; sets dP across venous tree
    "tissue_density_g_per_mm3": 1.04e-3,
    # ml/g/min; grey-matter order of magnitude per major division, white matter ~0.35
    "regional_cbf": {
        "Isocortex": 1.05, "OLF": 0.95, "HPF": 1.25, "STR": 1.00, "PAL": 1.05,
        "TH": 1.10, "HY": 1.05, "MB": 1.15, "P": 1.00, "MY": 1.00,
        "CBX": 1.30, "CNU": 1.00, "fiber tracts": 0.35, "default": 1.00,
    },
}


def velocity_mm_s(flow_nl_min: float, diameter_um: float) -> float:
    """Mean axial velocity in mm/s for a flow in nl/min through a circular tube."""
    area_um2 = math.pi * (diameter_um / 2.0) ** 2
    if area_um2 <= 0:
        return 0.0
    return float(abs(flow_nl_min) * 1e6 / area_um2 / 60.0 / 1000.0)


def _capillary_reference_velocity() -> float:
    """Velocity one capillary would have if its bed carried 1 ml/g/min."""
    paths = MEASURED["segments_per_mm3"] / _SEGMENTS_IN_SERIES
    q_per_path = 1.0 * ASSUMED["tissue_density_g_per_mm3"] * 1e6 / paths
    return velocity_mm_s(q_per_path, _D_CAP)


DERIVED = {
    "parallel_paths_per_mm3": (
        MEASURED["segments_per_mm3"] / _SEGMENTS_IN_SERIES),
    "capillary_diameter_um": _D_CAP,   # observed median, reused as the terminal calibre
    "capillary_reference_velocity_mm_s": round(_capillary_reference_velocity(), 4),
    "derivation_note": (
        "parallel paths per mm^3 = segments per mm^3 / segments in series per path; "
        "the measured block has {:.0f} segments/mm^3 and one capillary path crosses "
        "about {:.0f} segments in series, giving {:.0f} parallel paths/mm^3. "
        "Check: at 1 ml/g/min one path carries Q = CBF_mm3 / N and, with the measured "
        "median diameter {:.2f} um, reaches v = {:.2f} mm/s -- inside the 0.3-1.0 mm/s "
        "range reported for mouse cortical capillaries."
    ).format(MEASURED["segments_per_mm3"], _SEGMENTS_IN_SERIES,
             MEASURED["segments_per_mm3"] / _SEGMENTS_IN_SERIES, _D_CAP,
             _capillary_reference_velocity()),
}

# Pries-Secomb 1994, same coefficients as refbrain/hemodynamics.py
_CPAR = (0.80, -0.075, -11.0, 12.0)
_VISCPAR = (6.0, -0.085, 3.2, -2.44, -0.06, 0.645)
_W_UM = 1.1
_ETA_PLASMA = 1.0466
_K_POISEUILLE = 0.19635      # Q[nl/min] = K D^4 dP / (eta L), see hemodynamics.py


def viscosity_cp(d_um: float, haematocrit: float | None = None) -> float:
    """Pries-Secomb 1994 relative viscosity for a given tube diameter."""
    d = float(d_um)
    if d <= _W_UM + 0.05:
        d = _W_UM + 0.05
    hd = ASSUMED["haematocrit"] if haematocrit is None else float(haematocrit)
    c = ((_CPAR[0] + math.exp(_CPAR[1] * d))
         * (-1 + 1 / (1 + 10 ** _CPAR[2] * d ** _CPAR[3]))
         + 1 / (1 + 10 ** _CPAR[2] * d ** _CPAR[3]))
    eta45 = (_VISCPAR[0] * math.exp(_VISCPAR[1] * d) + _VISCPAR[2]
             + _VISCPAR[3] * math.exp(_VISCPAR[4] * d ** _VISCPAR[5]))
    hdfac = ((1 - hd) ** c - 1) / ((1 - 0.45) ** c - 1)
    sq = (d / (d - _W_UM)) ** 2
    return float((1 + (eta45 - 1) * hdfac * sq) * sq * _ETA_PLASMA)


# ------------------------------------------------------------- deterministic
def halton(index: int, base: int) -> float:
    f, r = 1.0, 0.0
    i = int(index)
    while i > 0:
        f /= base
        r += f * (i % base)
        i //= base
    return r


def _unit(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    return v / n if n > 1e-12 else np.array([1.0, 0.0, 0.0])


def _perp(v: np.ndarray) -> np.ndarray:
    a = np.array([0.0, 0.0, 1.0]) if abs(v[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    return _unit(np.cross(v, a))


@dataclass
class Vessel:
    vessel_id: str
    region_id: str
    tree: str                 # "artery" | "vein"
    generation: int
    parent: str | None
    a: tuple[float, float, float]
    b: tuple[float, float, float]
    diameter_um: float
    n_leaves: int             # leaves downstream of (and including) this segment
    flow_nl_min: float = 0.0
    status: str = "inferred"
    evidence: str = ""

    @property
    def length_um(self) -> float:
        return float(np.linalg.norm(np.subtract(self.b, self.a)))

    @property
    def velocity_mm_s(self) -> float:
        return velocity_mm_s(self.flow_nl_min, self.diameter_um)

    @property
    def reynolds(self) -> float:
        eta = viscosity_cp(self.diameter_um) * 1e-2      # cP -> g/(mm s)
        rho = 1.06e-3                                     # g/mm^3
        d_mm = self.diameter_um * 1e-3
        return rho * self.velocity_mm_s * d_mm / max(eta, 1e-12)

    @property
    def resistance(self) -> float:
        """mmHg per (nl/min); 0 resistance for a zero-length segment."""
        l = self.length_um
        if l <= 0:
            return 0.0
        return (viscosity_cp(self.diameter_um) * l
                / (_K_POISEUILLE * self.diameter_um ** 4))


@dataclass
class RegionVascularTree:
    region_id: str
    acronym: str
    volume_mm3: float
    cbf_ml_g_min: float
    radial_flow_nl_min: float        # CBF x mass, from published perfusion
    n_leaf: int
    n_real_paths: float
    coverage_fraction: float
    arterial: list = field(default_factory=list)
    venous: list = field(default_factory=list)
    notes: dict = field(default_factory=dict)

    @property
    def vessels(self) -> list:
        return self.arterial + self.venous

    @property
    def inlet_diameter_um(self) -> float:
        return self.arterial[0].diameter_um if self.arterial else 0.0

    @property
    def tree_flow_nl_min(self) -> float:
        return abs(self.arterial[0].flow_nl_min) if self.arterial else 0.0

    @property
    def venous_outlet_diameter_um(self) -> float:
        return self.venous[0].diameter_um if self.venous else 0.0

    @property
    def total_length_um(self) -> float:
        return sum(v.length_um for v in self.vessels)

    @property
    def capillary_velocity_mm_s(self) -> float:
        """Velocity the real capillary bed would have at this region's CBF."""
        if self.n_real_paths <= 0:
            return 0.0
        return velocity_mm_s(self.radial_flow_nl_min / self.n_real_paths, _D_CAP)


# ------------------------------------------------------------------- growing
def _leaf_length_um() -> float:
    return ASSUMED["capillary_length_um"]


def _branch_length_um(radius_um: float, depth: int) -> float:
    total = ASSUMED["path_to_radius_ratio"] * radius_um - _leaf_length_um()
    return max(radius_um * 0.08, total / max(1, depth))


def _grow(region_id: str, tree: str, start: np.ndarray, direction: np.ndarray,
          d_inlet: float, n_leaf: int, radius_um: float, rng: np.random.Generator,
          d_scale: float) -> list:
    """One bifurcating tree. Diameters follow Murray's cube law exactly."""
    depth = max(1, int(math.ceil(math.log2(max(2, n_leaf)))))
    l_branch = _branch_length_um(radius_um, depth)
    l_leaf = _leaf_length_um()
    vessels: list[Vessel] = []
    serial = [0]

    def add(parent, gen, a, dirv, d, nl, length):
        serial[0] += 1
        vid = f"SYN:{region_id}:{tree}:{serial[0]}"
        jitter = rng.normal(0.0, ASSUMED["tortuosity_sigma"])
        dv = _unit(dirv + _perp(dirv) * jitter * 0.35)
        b = a + dv * length
        vessels.append(Vessel(vid, region_id, tree, gen, parent,
                              (float(a[0]), float(a[1]), float(a[2])),
                              (float(b[0]), float(b[1]), float(b[2])),
                              float(d), int(nl)))
        return vid, b, dv

    trunk = max(l_leaf, radius_um * ASSUMED["trunk_length_fraction"])
    vid, end, dirv = add(None, 0, start, direction, d_inlet * d_scale, n_leaf, trunk)
    if n_leaf <= 1:
        vessels[0].diameter_um = max(_D_CAP, vessels[0].diameter_um)
        return vessels

    # iterative split of leaf counts
    stack = [(vid, 1, end, dirv, d_inlet * d_scale, n_leaf)]
    while stack:
        pid, gen, p_end, p_dir, d_par, n_par = stack.pop()
        if n_par <= 1:
            continue
        n_l = n_par // 2
        n_r = n_par - n_l
        d_l = d_par * (n_l / n_par) ** (1.0 / 3.0)
        d_r = d_par * (n_r / n_par) ** (1.0 / 3.0)
        length = l_leaf if n_par == 2 else l_branch
        base = _perp(p_dir)
        # random roll of the split plane so the tree fills the region in 3D
        roll = rng.uniform(0.0, 2.0 * math.pi)
        perp2 = np.cross(p_dir, base)
        base = _unit(base * math.cos(roll) + perp2 * math.sin(roll))
        kids = []
        for sign, dn, nn, dd in ((+1, n_l, n_l, d_l), (-1, n_r, n_r, d_r)):
            ang = float(np.clip(rng.normal(ASSUMED["branch_angle_mean_rad"],
                                           ASSUMED["branch_angle_sd_rad"]),
                                0.12, 1.15)) * sign
            rot = math.cos(ang) * p_dir + math.sin(ang) * base
            child_id, c_end, c_dir = add(pid, gen, p_end, _unit(rot), dd, nn, length)
            kids.append((child_id, gen + 1, c_end, c_dir, dd, nn))
        stack.extend(reversed(kids))
    return vessels


def _assign_flow(vessels: list, total_flow: float) -> None:
    """Split flow proportional to downstream leaf count (series-parallel exact)."""
    n_root = vessels[0].n_leaves
    for v in vessels:
        v.flow_nl_min = total_flow * v.n_leaves / n_root


def _tree_resistance(vessels: list) -> float:
    """Exact series/parallel resistance of the grown tree, mmHg/(nl/min)."""
    by_id = {v.vessel_id: v for v in vessels}
    children: dict = {}
    for v in vessels:
        if v.parent:
            children.setdefault(v.parent, []).append(v.vessel_id)

    def r_of(vid, memo):
        if vid in memo:
            return memo[vid]
        v = by_id[vid]
        r_self = v.resistance
        kids = children.get(vid)
        if not kids:
            r = r_self
        else:
            r_kids = 1.0 / sum(1.0 / r_of(k, memo) for k in kids)
            r = r_self + r_kids
        memo[vid] = r
        return r

    return r_of(vessels[0].vessel_id, {})


def cbf_for(ancestor_acronyms: list, own_acronym: str) -> tuple[float, str]:
    """Pick a regional CBF order of magnitude and the group that supplied it."""
    table = ASSUMED["regional_cbf"]
    chain = [own_acronym] + list(ancestor_acronyms)
    # most specific first: continue until the chain returns to a top division
    for acr in chain:
        if acr in table:
            return table[acr], acr
    return table["default"], "default"


def build_region_tree(region_id: str, acronym: str, volume_mm3: float,
                      centroid_um: tuple[float, float, float], radius_um: float,
                      n_leaf: int, seed: int, cbf: float, cbf_group: str) -> RegionVascularTree:
    """Grow the arterial tree and its mirrored venous tree for one region."""
    n_leaf = int(max(1, min(1024, n_leaf)))
    d_cap = _D_CAP
    d_inlet = d_cap * n_leaf ** (1.0 / 3.0)

    mass_g = volume_mm3 * ASSUMED["tissue_density_g_per_mm3"]
    radial_flow = cbf * mass_g * 1e6                     # ml/min -> nl/min
    n_real = volume_mm3 * DERIVED["parallel_paths_per_mm3"]

    rng = np.random.default_rng(seed)
    cen = np.asarray(centroid_um, dtype=float)
    phi = halton(seed % 9973 + 1, 2) * 2.0 * math.pi
    ct = 2.0 * halton(seed % 9967 + 3, 3) - 1.0
    st = math.sqrt(max(0.0, 1.0 - ct * ct))
    offset = np.array([st * math.cos(phi), st * math.sin(phi), ct]) * radius_um
    start = cen - offset            # pial surface, opposite side of the centroid
    outward_in = _unit(cen - start)

    art = _grow(region_id, "artery", start, outward_in, d_inlet, n_leaf,
                radius_um, rng, 1.0)
    # the vein leaves the region on the opposite side, as a real draining venule does
    v_start = cen + offset
    v_in = _unit(cen - v_start)
    ven = _grow(region_id, "vein", v_start, v_in, d_inlet, n_leaf,
                radius_um, rng, ASSUMED["venous_dilation_diameter"])

    # --- arterial flow: drive the tree with the arterio-venous pressure gap of
    # the region, not with the published CBF, so that the result is a prediction
    # that can be compared with the published CBF instead of restating it.
    r_art = _tree_resistance(art)
    dp_art = ASSUMED["capillary_pressure_mmhg"] / 2.0
    q_art = dp_art / r_art if r_art > 0 else 0.0
    _assign_flow(art, q_art)

    r_ven = _tree_resistance(ven)
    dp_ven = ASSUMED["capillary_pressure_mmhg"] - ASSUMED["outlet_pressure_mmhg"]
    q_ven = dp_ven / r_ven if r_ven > 0 else 0.0
    _assign_flow(ven, q_ven * ASSUMED["venous_dilation_flow"])

    coverage = q_art / radial_flow if radial_flow > 0 else 0.0

    return RegionVascularTree(
        region_id=region_id, acronym=acronym, volume_mm3=volume_mm3,
        cbf_ml_g_min=cbf, radial_flow_nl_min=radial_flow, n_leaf=n_leaf,
        n_real_paths=n_real, coverage_fraction=coverage,
        arterial=art, venous=ven,
        notes={
            "cbf_group": cbf_group,
            "depth": max(v.generation for v in art),
            "inlet_diameter_um": round(art[0].diameter_um, 2),
            "outlet_diameter_um": round(ven[0].diameter_um, 2),
            "arterial_resistance_mmhg_per_nl_min": round(r_art, 6),
            "venous_resistance_mmhg_per_nl_min": round(r_ven, 6),
            "arterial_flow_nl_min": round(q_art, 4),
            "venous_flow_nl_min": round(q_ven, 4),
            "dp_arterial_mmhg": dp_art,
            "dp_venous_mmhg": dp_ven,
            "represented_fraction_of_capillary_cross_section":
                round(n_leaf / n_real, 8) if n_real > 0 else 0.0,
            "capillary_velocity_mm_s": round(
                velocity_mm_s(radial_flow / n_real, d_cap) if n_real > 0 else 0.0, 4),
            "murray_closed": True,
        })


def allocate_leaves(volumes: list, budget_vessels: int, min_leaf: int = 4,
                    max_leaf: int = 512) -> list:
    """Give each region a leaf count proportional to its volume, inside a budget.

    One tree with ``n`` leaves has ``2n-1`` segments; both trees together cost
    ``4n-2``.  Leaves are capped so that a single large region cannot eat the
    whole budget and floored so that every region still gets a tree.
    """
    vols = np.asarray([max(v, 0.0) for v in volumes], dtype=float)
    n = len(vols)
    if n == 0:
        return []
    max_total = max(1, budget_vessels // 4)
    max_leaf = int(max(min_leaf, min(max_leaf, max_total // max(1, n) * 4)))
    share = vols / vols.sum() if vols.sum() > 0 else np.full(n, 1.0 / n)
    leaves = np.clip(np.round(share * max_total), min_leaf, max_leaf)
    return [int(x) for x in leaves]


def build_all(regions: list, budget_vessels: int = 40000) -> dict:
    """Grow trees for every supplied region."""
    leaves = allocate_leaves([r["volume_mm3"] for r in regions], budget_vessels)
    trees = []
    for r, nl in zip(regions, leaves):
        cbf, group = cbf_for(r.get("ancestors", []), r["acronym"])
        trees.append(build_region_tree(
            r["region_id"], r["acronym"], r["volume_mm3"], r["centroid_um"],
            r["radius_um"], nl, r["seed"], cbf, group))
    total = sum(len(t.vessels) for t in trees)
    return {
        "trees": trees,
        "n_regions": len(trees),
        "n_vessels": total,
        "volume_covered_mm3": round(sum(t.volume_mm3 for t in trees), 3),
    }
