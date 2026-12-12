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
MIN_SEGMENT_UM = 5.0         # keeps every segment's resistance strictly positive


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
class RegionMask:
    """Fast "am I still inside this label" query on the annotation volume.

    The tree must follow the region's real shape, not an equivalent sphere: a
    cortical layer is a thin sheet, and a ballistic tree grown from a sphere
    around its centroid leaves the layer immediately.  Every step is therefore
    marched against the label mask and the branch turns when it hits the border.
    """

    STEP_UM_DEFAULT = 25.0

    def __init__(self, mask: np.ndarray, spacing_um: float):
        self.mask = mask
        self.shape = np.asarray(mask.shape, dtype=np.int64)
        self.spacing = float(spacing_um)

    def inside(self, p_um: np.ndarray) -> bool:
        c = np.rint(np.asarray(p_um, dtype=float) / self.spacing).astype(np.int64)
        if np.any(c < 0) or np.any(c >= self.shape):
            return False
        return bool(self.mask[c[0], c[1], c[2]])

    def free_length(self, start: np.ndarray, direction: np.ndarray,
                    max_len_um: float, step_um: float | None = None) -> float:
        """Distance from ``start`` along ``direction`` until the label ends."""
        step = step_um or self.STEP_UM_DEFAULT
        n = int(max(2, math.floor(max_len_um / step) + 1))
        ts = np.arange(n, dtype=float) * step
        pts = np.asarray(start, dtype=float)[None, :] + direction[None, :] * ts[:, None]
        idx = np.rint(pts / self.spacing).astype(np.int64)
        ok = np.all((idx >= 0) & (idx < self.shape), axis=1)
        ins = np.zeros(n, dtype=bool)
        if ok.any():
            sel = idx[ok]
            ins[ok] = self.mask[sel[:, 0], sel[:, 1], sel[:, 2]]
        if ins.all():
            return float(ts[-1])
        first_out = int(np.argmax(~ins))
        return float(ts[max(0, first_out - 1)])

    def boundary_point(self, centre: np.ndarray, direction: np.ndarray,
                       max_len_um: float, step_um: float = 25.0) -> np.ndarray:
        """Last inside point walking outward from ``centre`` along ``direction``."""
        d = _unit(np.asarray(direction, dtype=float))
        free = self.free_length(centre, d, max_len_um, step_um)
        p = np.asarray(centre, dtype=float) + d * free
        if self.inside(p):
            return p
        # fall back to a bisection so the entry point sits on the surface
        a, b = np.asarray(centre, dtype=float), p
        for _ in range(12):
            m = 0.5 * (a + b)
            if self.inside(m):
                a = m
            else:
                b = m
        return a

    def ray_extent_um(self, origin_um, direction: np.ndarray,
                      max_len_um: float = 8000.0) -> float:
        """How far the label extends from an interior point along one direction."""
        d = _unit(np.asarray(direction, dtype=float))
        out = self.free_length(origin_um, d, max_len_um)
        back = self.free_length(origin_um, -d, max_len_um)
        return float(out + back)


def _leaf_length_um() -> float:
    return ASSUMED["capillary_length_um"]


class _SphereMask:
    """Fallback geometry for a region with no annotation mask."""

    def __init__(self, centre: np.ndarray, radius_um: float, spacing_um: float = 25.0):
        self.centre = np.asarray(centre, dtype=float)
        self.radius = float(radius_um)
        self.spacing = spacing_um
        side = int(2 * self.radius / spacing_um) + 5
        self.shape = np.array([side, side, side])
        self.mask = None

    def inside(self, p_um: np.ndarray) -> bool:
        return float(np.linalg.norm(np.asarray(p_um, dtype=float) - self.centre)) <= self.radius

    def free_length(self, start: np.ndarray, direction: np.ndarray,
                    max_len_um: float, step_um: float | None = None) -> float:
        step = step_um or 25.0
        n = int(max(2, math.floor(max_len_um / step) + 1))
        ts = np.arange(n, dtype=float) * step
        pts = np.asarray(start, dtype=float)[None, :] + np.asarray(direction)[None, :] * ts[:, None]
        r = np.linalg.norm(pts - self.centre[None, :], axis=1)
        out = np.flatnonzero(r > self.radius)
        if out.size == 0:
            return float(ts[-1])
        return float(ts[max(0, int(out[0]) - 1)])

    def boundary_point(self, centre: np.ndarray, direction: np.ndarray,
                       max_len_um: float, step_um: float = 25.0) -> np.ndarray:
        d = _unit(np.asarray(direction, dtype=float))
        return np.asarray(centre, dtype=float) + d * self.free_length(centre, d, max_len_um, step_um)

    def ray_extent_um(self, origin_um, direction: np.ndarray, max_len_um: float = 8000.0) -> float:
        return self.free_length(origin_um, _unit(np.asarray(direction, dtype=float)), max_len_um) \
            + self.free_length(origin_um, -_unit(np.asarray(direction, dtype=float)), max_len_um)


def _grow(region_id: str, tree: str, entry: np.ndarray, direction: np.ndarray,
          d_inlet: float, n_leaf: int, rng: np.random.Generator,
          d_scale: float, mask: RegionMask, reach_um: float) -> list:
    """One bifurcating tree that stays inside its region.

    Diameters follow Murray's cube law exactly.  Segment length is the shorter of
    the planned length and the free space ahead of the branch, so a tree in a
    thin sheet flattens out instead of drilling out of it; when a branch is
    blocked it turns tangentially and keeps its share of the leaves.
    """
    depth = max(1, int(math.ceil(math.log2(max(2, n_leaf)))))
    path_budget = ASSUMED["path_to_radius_ratio"] * reach_um
    l_branch = max(45.0, (path_budget - _leaf_length_um()) / depth)
    l_leaf = _leaf_length_um()
    min_len = 20.0
    vessels: list[Vessel] = []
    serial = [0]

    def record(parent, gen, a, b, d, nl):
        serial[0] += 1
        vid = f"SYN:{region_id}:{tree}:{serial[0]}"
        vessels.append(Vessel(vid, region_id, tree, gen, parent,
                              (float(a[0]), float(a[1]), float(a[2])),
                              (float(b[0]), float(b[1]), float(b[2])),
                              float(d), int(nl)))
        return vid

    def advance(a, dirv, want):
        """Step along dirv, turning tangentially if the region ends first."""
        d = _unit(dirv)
        free = mask.free_length(a, d, want + min_len)
        if free >= want:
            return a + d * want, d, False
        if free >= min_len:
            return a + d * free, d, True
        # blocked: pick the tangential candidate that runs longest
        base = _perp(d)
        best = None
        for k in range(6):
            roll = rng.uniform(0.0, 2.0 * math.pi)
            cand = _unit(base * math.cos(roll) + np.cross(d, base) * math.sin(roll))
            f = mask.free_length(a, cand, want + min_len)
            if best is None or f > best[1]:
                best = (cand, f)
        cand, f = best
        # a segment must have a positive length, otherwise its hydraulic
        # resistance is zero and a parallel set of them would short-circuit
        step = min(want, max(f, MIN_SEGMENT_UM))
        return a + cand * step, cand, True

    trunk_want = max(l_leaf, 0.45 * path_budget)
    b, dirv, _ = advance(entry, direction, trunk_want)
    root_id = record(None, 0, entry, b, d_inlet * d_scale, n_leaf)
    if n_leaf <= 1:
        vessels[0].diameter_um = max(_D_CAP, vessels[0].diameter_um)
        return vessels

    stack = [(root_id, 1, b, dirv, d_inlet * d_scale, n_leaf)]
    while stack:
        pid, gen, p_end, p_dir, d_par, n_par = stack.pop()
        if n_par <= 1:
            continue
        n_l = n_par // 2
        n_r = n_par - n_l
        d_l = d_par * (n_l / n_par) ** (1.0 / 3.0)
        d_r = d_par * (n_r / n_par) ** (1.0 / 3.0)
        want = l_leaf if n_par == 2 else l_branch
        base = _perp(p_dir)
        roll = rng.uniform(0.0, 2.0 * math.pi)
        perp2 = np.cross(p_dir, base)
        base = _unit(base * math.cos(roll) + perp2 * math.sin(roll))
        kids = []
        for sign, nn, dd in ((+1, n_l, d_l), (-1, n_r, d_r)):
            ang = float(np.clip(rng.normal(ASSUMED["branch_angle_mean_rad"],
                                           ASSUMED["branch_angle_sd_rad"]),
                                0.12, 1.15)) * sign
            rot = math.cos(ang) * p_dir + math.sin(ang) * base
            jitter = rng.normal(0.0, ASSUMED["tortuosity_sigma"]) * 0.25
            rot = _unit(rot + _perp(rot) * jitter)
            c_end, c_dir, _blocked = advance(p_end, rot, want)
            child_id = record(pid, gen, p_end, c_end, dd, nn)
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
            r_kids = 1.0 / sum(1.0 / max(r_of(k, memo), 1e-12) for k in kids)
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
                      n_leaf: int, seed: int, cbf: float, cbf_group: str,
                      mask: "RegionMask | None" = None,
                      extent_um: tuple[float, float, float] | None = None,
                      anchor_um: tuple[float, float, float] | None = None) -> RegionVascularTree:
    """Grow the arterial tree and its mirrored venous tree for one region.

    ``mask`` is the region's own annotation mask.  When it is supplied the tree
    follows the real shape; otherwise a sphere of ``radius_um`` is used, which is
    only appropriate for regions that really are blobs.
    """
    n_leaf = int(max(1, min(1024, n_leaf)))
    d_cap = _D_CAP
    d_inlet = d_cap * n_leaf ** (1.0 / 3.0)

    mass_g = volume_mm3 * ASSUMED["tissue_density_g_per_mm3"]
    radial_flow = cbf * mass_g * 1e6                     # ml/min -> nl/min
    n_real = volume_mm3 * DERIVED["parallel_paths_per_mm3"]

    rng = np.random.default_rng(seed)
    cen = np.asarray(centroid_um, dtype=float)
    origin = np.asarray(anchor_um if anchor_um is not None else centroid_um, dtype=float)
    phi = halton(seed % 9973 + 1, 2) * 2.0 * math.pi
    ct = 2.0 * halton(seed % 9967 + 3, 3) - 1.0
    st = math.sqrt(max(0.0, 1.0 - ct * ct))
    direction = np.array([st * math.cos(phi), st * math.sin(phi), ct])

    if mask is not None:
        # Grow along the region's own longest axis.  A cortical layer is a sheet:
        # a direction picked at random crosses its 200 um thickness and would
        # collapse the whole tree, while the in-plane axis gives it room.
        max_reach = float(np.linalg.norm(np.asarray(mask.shape) * mask.spacing))
        best_dir, best_span = None, -1.0
        for k in range(16):
            u = 2.0 * halton(seed % 9949 + k * 7 + 1, 2) - 1.0
            th = 2.0 * math.pi * halton(seed % 9931 + k * 11 + 3, 3)
            r = math.sqrt(max(0.0, 1.0 - u * u))
            cand = np.array([r * math.cos(th), r * math.sin(th), u])
            span = mask.ray_extent_um(origin, cand, max_reach)
            if span > best_span:
                best_span, best_dir = span, cand
        direction = _unit(best_dir)
        entry = mask.boundary_point(origin, direction, max_reach)
        reach = best_span
        if reach < 60.0:
            reach = max(float(radius_um), 60.0)
        inward = _unit(origin - entry)
    else:
        entry = origin - direction * radius_um
        inward = _unit(origin - entry)
        reach = float(radius_um)

    art = _grow(region_id, "artery", entry, inward, d_inlet, n_leaf,
                rng, 1.0, mask or _SphereMask(cen, reach), reach)

    # the vein leaves the region on the opposite side, as a real draining venule does
    if mask is not None:
        v_entry = mask.boundary_point(origin, -direction, max_reach)
        v_in = _unit(origin - v_entry)
    else:
        v_entry = origin + direction * radius_um
        v_in = _unit(origin - v_entry)
    ven = _grow(region_id, "vein", v_entry, v_in, d_inlet, n_leaf,
                rng, ASSUMED["venous_dilation_diameter"], mask or _SphereMask(cen, reach),
                reach)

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
            "reach_um": round(float(reach), 1),
            "growth": "inside the region's own annotation mask" if mask is not None
                      else "inside an equivalent sphere (no mask supplied)",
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


def build_all(regions: list, budget_vessels: int = 40000, index=None,
              spacing_um: float = 50.0) -> dict:
    """Grow trees for every supplied region.

    When ``index`` (the annotation volume) is given, each tree is grown inside
    that region's own label mask instead of inside a sphere sized from its volume.
    """
    leaves = allocate_leaves([r["volume_mm3"] for r in regions], budget_vessels)
    trees = []
    for r, nl in zip(regions, leaves):
        cbf, group = cbf_for(r.get("ancestors", []), r["acronym"])
        mask = None
        if index is not None:
            mask = RegionMask(index == r["allen_id"], spacing_um)
        trees.append(build_region_tree(
            r["region_id"], r["acronym"], r["volume_mm3"], r["centroid_um"],
            r["radius_um"], nl, r["seed"], cbf, group, mask=mask,
            anchor_um=r.get("anchor_um")))
    total = sum(len(t.vessels) for t in trees)
    return {
        "trees": trees,
        "n_regions": len(trees),
        "n_vessels": total,
        "volume_covered_mm3": round(sum(t.volume_mm3 for t in trees), 3),
        "mask_aware": index is not None,
    }
