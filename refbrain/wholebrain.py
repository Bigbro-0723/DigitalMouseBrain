"""Whole-brain structural views from the Allen CCF 2017 annotation.

The demo page originally showed only the SSp vessel block, which made the
reference brain look like a local vascular picture.  This module renders the
whole-brain annotation volume (all 1327 structures) as three orthogonal series
of slices, plus a static PNG for reports, and exposes the per-slice label maps
so the browser can answer "which structure is at this pixel?".

Nothing here is registered to the vascular block: the block is attached to SSp
at region level only (see the `registration` table).
"""
from __future__ import annotations

import base64
import struct
import zlib
from pathlib import Path

import numpy as np

SPACING_UM = 100.0          # label_index_100um is downsampled by 10 from the 10 um volume
PLANES = ("coronal", "sagittal", "horizontal")


# --------------------------------------------------------------- label tables
def _rgb(hex_str: str, darken: float = 1.0) -> tuple[int, int, int]:
    h = (hex_str or "FFFFFF").lstrip("#")
    if len(h) != 6:
        h = "FFFFFF"
    r, g, b = (int(h[i:i + 2], 16) for i in (0, 2, 4))
    return (int(r * darken), int(g * darken), int(b * darken))


def label_table(con) -> dict[int, dict]:
    """allen_id -> {acronym, name, color, volume_mm3, has_voxels} for the labels used."""
    out = {}
    for r in con.execute(
            "SELECT allen_id, acronym, name, color_hex, volume_um3, has_voxels FROM structures"):
        out[int(r["allen_id"])] = {
            "acronym": r["acronym"], "name": r["name"],
            "color": _rgb(r["color_hex"] or "FFFFFF", 0.92),
            "volume_mm3": round((r["volume_um3"] or 0) / 1e9, 4),
            "has_voxels": bool(r["has_voxels"]),
        }
    return out


def coverage_lookup(con) -> dict[int, dict]:
    out = {}
    for r in con.execute(
            "SELECT s.allen_id, c.modality, c.status FROM coverage c "
            "JOIN structures s ON s.structure_id=c.structure_id"):
        out.setdefault(int(r["allen_id"]), {})[r["modality"]] = r["status"]
    return out


# ------------------------------------------------------------------- slicing
def _slice(index: np.ndarray, plane: str, position: int) -> np.ndarray:
    if plane == "coronal":            # AP fixed -> (DV, ML), row 0 = dorsal
        return index[position, :, :]
    if plane == "sagittal":           # ML fixed -> (AP, DV) -> transpose to (DV, AP)
        return index[:, :, position].T
    if plane == "horizontal":         # DV fixed -> (AP, ML), row 0 = anterior
        return index[:, position, :]
    raise ValueError(f"unknown plane {plane}")


def _extent(plane: str, array: np.ndarray) -> dict:
    """Physical extent of a slice in um, plus which axis the slice is cut along."""
    if plane == "coronal":
        return {"position_axis": "AP", "horizontal_um": array.shape[1] * SPACING_UM,
                "horizontal_axis": "ML (left-right)", "vertical_um": array.shape[0] * SPACING_UM,
                "vertical_axis": "DV (dorsal at top)"}
    if plane == "sagittal":
        return {"position_axis": "ML", "horizontal_um": array.shape[1] * SPACING_UM,
                "horizontal_axis": "AP (anterior left)", "vertical_um": array.shape[0] * SPACING_UM,
                "vertical_axis": "DV (dorsal at top)"}
    return {"position_axis": "DV", "horizontal_um": array.shape[1] * SPACING_UM,
            "horizontal_axis": "ML (left-right)", "vertical_um": array.shape[0] * SPACING_UM,
            "vertical_axis": "AP (anterior at top)"}


def slice_positions(index: np.ndarray, plane: str, n: int) -> list[int]:
    """Evenly spaced slice indices that carry a meaningful share of the brain.

    Frames are restricted to slices with at least 15% of the busiest slice's
    labelled area, so the viewer never shows empty or sliver frames from the
    volume's 0-label margins.
    """
    axis = {"coronal": 0, "sagittal": 2, "horizontal": 1}[plane]
    others = tuple(a for a in range(3) if a != axis)
    per_slice = (index > 0).sum(axis=others)
    if per_slice.max() == 0:
        return [int(index.shape[axis] // 2)]
    keep = np.nonzero(per_slice >= 0.15 * per_slice.max())[0]
    lo, hi = int(keep.min()), int(keep.max())
    if n <= 1:
        return [int((lo + hi) // 2)]
    return [int(round(lo + (hi - lo) * i / (n - 1))) for i in range(n)]


def pack_slices(index: np.ndarray, plane: str, n: int) -> tuple[list[dict], list[int]]:
    """Slices as compact uint16 label indices.

    Allen ids go up to ~1.1e6 so 2 bytes cannot hold them; the ids present in
    the volume are remapped once to a dense 0..N table (``searchsorted``) and
    the browser maps back through ``label_ids``.
    """
    present = np.unique(index)
    out = []
    for pos in slice_positions(index, plane, n):
        arr = _slice(index, plane, pos)
        arr16 = np.searchsorted(present, arr).astype("<u2")
        out.append({
            "plane": plane,
            "index": pos,
            "position_um": pos * SPACING_UM,
            "w": int(arr.shape[1]),
            "h": int(arr.shape[0]),
            "labels": base64.b64encode(np.ascontiguousarray(arr16).tobytes()).decode("ascii"),
            "extent": _extent(plane, arr),
            "labelled_fraction": round(float((arr > 0).mean()), 4),
        })
    return out, [int(v) for v in present]


# --------------------------------------------------------------------- render
def _png(path: Path, rgb: np.ndarray):
    """Minimal PNG encoder (truecolour, 8 bit) so the project keeps numpy as its
    only third-party dependency."""
    h, w, _ = rgb.shape
    raw = b"".join(b"\x00" + rgb[y].tobytes() for y in range(h))

    def chunk(tag: bytes, data: bytes) -> bytes:
        body = tag + data
        return struct.pack(">I", len(data)) + body + struct.pack(">I", zlib.crc32(body) & 0xFFFFFFFF)

    png = (b"\x89PNG\r\n\x1a\n"
           + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 2, 0, 0, 0))
           + chunk(b"IDAT", zlib.compress(raw, 9))
           + chunk(b"IEND", b""))
    path.write_bytes(png)


def render_slice(arr: np.ndarray, table: dict[int, dict], upsample: int = 6,
                 highlight: set[int] | None = None, background=(18, 24, 32)) -> np.ndarray:
    """Colour a label slice, add region boundaries, a 1 mm scale bar and an
    optional highlighted region (tinted + outlined), used to mark SSp."""
    lut = np.zeros((int(arr.max()) + 2, 3), dtype=np.uint8)
    lut[:, :] = background
    for lab, meta in table.items():
        if lab < len(lut) and meta["has_voxels"]:
            lut[lab] = meta["color"]

    rgb = lut[arr].astype(np.int16)
    # boundaries between different labels
    edge = np.zeros(arr.shape, dtype=bool)
    edge[:-1, :] |= arr[:-1, :] != arr[1:, :]
    edge[:, :-1] |= arr[:, :-1] != arr[:, 1:]
    rgb[edge & (arr > 0)] = (24, 28, 34)

    if highlight:
        mask = np.isin(arr, list(highlight))
        # tint the highlighted region so it reads as an area, not just an edge
        rgb[mask] = (0.45 * rgb[mask] + 0.55 * np.array([0, 235, 235])).astype(np.int16)
        ring = np.zeros_like(mask)
        ring[:-1, :] |= mask[:-1, :] != mask[1:, :]
        ring[:, :-1] |= mask[:, :-1] != mask[:, 1:]
        ring &= mask
        rgb[ring] = (0, 255, 255)

    big = np.repeat(np.repeat(rgb.astype(np.uint8), upsample, 0), upsample, 1)

    bar_len = int(round(1000.0 / SPACING_UM)) * upsample        # 1 mm
    y0 = big.shape[0] - 10
    x0 = 12
    big[max(0, y0 - 3):y0, x0:x0 + bar_len] = (235, 235, 235)
    return big


def write_pngs(con, derived_dir, index: np.ndarray, highlight_ssp: bool = True) -> dict:
    """Write one PNG per plane plus a three-panel montage; return their paths."""
    table = label_table(con)
    ssp = con.execute("SELECT allen_id FROM structures WHERE acronym='SSp'").fetchone()
    highlight = set()
    if highlight_ssp and ssp:
        highlight = {int(r["allen_id"]) for r in con.execute(
            "WITH RECURSIVE sub(id) AS (SELECT ? UNION ALL "
            "SELECT s.allen_id FROM structures s JOIN sub ON s.parent_id = 'RB:STR:CCF2017:' || sub.id) "
            "SELECT s.allen_id AS allen_id FROM structures s JOIN sub ON s.allen_id = sub.id",
            (int(ssp["allen_id"]),))}
    derived_dir = Path(derived_dir)
    out = {}
    # one representative section per plane, chosen at the middle of the brain
    picks = {"coronal": index.shape[0] // 2,
             "sagittal": index.shape[2] // 2,
             "horizontal": int(index.shape[1] * 0.42)}
    panels = []
    panel_labels = []
    target_h = 640
    for plane, pos in picks.items():
        arr = _slice(index, plane, pos)
        # scale each panel so the montage panels share a height
        ups = max(1, int(round(target_h / arr.shape[0])))
        big = render_slice(arr, table, upsample=ups, highlight=highlight)
        path = derived_dir / f"whole_brain_{plane}.png"
        _png(path, big)
        out[plane] = {"path": str(path), "position_um": pos * SPACING_UM,
                      "width_px": int(big.shape[1]), "height_px": int(big.shape[0]),
                      "upsample": ups}
        panels.append(big)
        panel_labels.append(plane)

    target = max(p.shape[0] for p in panels)
    padded = []
    for p in panels:
        if p.shape[0] < target:
            pad = np.full((target - p.shape[0], p.shape[1], 3), 18, dtype=np.uint8)
            p = np.vstack([p, pad])
        padded.append(p)
        padded.append(np.full((target, 8, 3), 250, dtype=np.uint8))
    montage = np.hstack(padded[:-1])
    path = derived_dir / "whole_brain_montage.png"
    _png(path, montage)
    out["montage"] = {"path": str(path), "width_px": int(montage.shape[1]),
                      "height_px": int(montage.shape[0]),
                      "panels": panel_labels,
                      "scale_bar": "1 mm, lower-left of each panel"}
    return out


def build_payload(con, derived_dir, slices_per_plane: int = 12) -> dict:
    """Everything the browser needs for an interactive whole-brain viewer."""
    from . import store
    index = store.load_label_index(derived_dir)
    table = label_table(con)
    cov = coverage_lookup(con)
    ssp = con.execute("SELECT allen_id FROM structures WHERE acronym='SSp'").fetchone()
    ssp_ids = []
    if ssp:
        ssp_ids = [int(r["allen_id"]) for r in con.execute(
            "WITH RECURSIVE sub(id) AS (SELECT ? UNION ALL "
            "SELECT s.allen_id FROM structures s JOIN sub ON s.parent_id = 'RB:STR:CCF2017:' || sub.id) "
            "SELECT s.allen_id AS allen_id FROM structures s JOIN sub ON s.allen_id = sub.id",
            (int(ssp["allen_id"]),))]
    planes, label_ids = {}, None
    for plane, n in (("coronal", slices_per_plane), ("sagittal", max(3, slices_per_plane // 2)),
                     ("horizontal", max(3, slices_per_plane // 2))):
        planes[plane], label_ids = pack_slices(index, plane, n)
    return {
        "volume_voxels": list(index.shape),
        "voxel_um": SPACING_UM,
        "fields_um": {"ap": index.shape[0] * SPACING_UM, "dv": index.shape[1] * SPACING_UM,
                      "ml": index.shape[2] * SPACING_UM},
        "label_ids": label_ids,
        "n_structures": len(table),
        "n_labelled_voxels": int((index > 0).sum()),
        "labelled_fraction": round(float((index > 0).mean()), 4),
        "labels": {str(k): v for k, v in table.items() if v["has_voxels"]},
        "coverage": {str(k): v for k, v in cov.items()},
        "ssp_label_ids": ssp_ids,
        "planes": planes,
    }
