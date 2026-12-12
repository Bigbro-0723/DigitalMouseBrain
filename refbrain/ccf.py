"""Allen CCF 2017 structure ontology + annotation volume index."""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import ids
from .nrrd import read_nrrd, spacing_um

# CCF annotation layout, validated on the file shipped in data/raw:
#   axis 0 = AP (anterior -> posterior), 1320 voxels
#   axis 1 = DV (dorsal  -> ventral),     800 voxels
#   axis 2 = ML (left    -> right),      1140 voxels, midline at 570
# Landmarks used for the check: MOB (AP 24-276 voxels), SIM/cerebellum (AP 1008-1239).
CCF_AXES = ("AP", "DV", "ML")


@dataclass
class Structure:
    allen_id: int
    acronym: str
    name: str
    parent_allen_id: int | None
    st_level: int
    graph_order: int
    children: list
    color_hex: str = "FFFFFF"

    @property
    def id(self) -> str:
        return ids.structure_id(self.allen_id)


class StructureGraph:
    def __init__(self, path):
        payload = json.loads(Path(path).read_text(encoding="utf-8"))
        root = payload["msg"][0]
        self.flat: dict[int, Structure] = {}
        self._order: list[int] = []
        self._walk(root)
        self.by_acronym = {s.acronym: s for s in self.flat.values()}

    def _walk(self, node: dict):
        st = Structure(
            allen_id=node["id"], acronym=node.get("acronym", ""), name=node.get("name", ""),
            parent_allen_id=node.get("parent_structure_id"), st_level=node.get("st_level", 0),
            graph_order=node.get("graph_order", 0), children=[c["id"] for c in node.get("children", [])],
            color_hex=node.get("color_hex_triplet", "FFFFFF"),
        )
        self.flat[st.allen_id] = st
        self._order.append(st.allen_id)
        for child in node.get("children", []):
            self._walk(child)

    def __len__(self) -> int:
        return len(self.flat)

    def get(self, key: int | str) -> Structure:
        if isinstance(key, str):
            if key.isdigit():
                return self.flat[int(key)]
            return self.by_acronym[key]
        return self.flat[key]

    def ancestors(self, key: int | str, include_self: bool = True) -> list[Structure]:
        st = self.get(key)
        out = [st] if include_self else []
        while st.parent_allen_id is not None:
            st = self.flat[st.parent_allen_id]
            out.append(st)
        return out

    def descendants(self, key: int | str) -> list[int]:
        out, stack = [], [self.get(key).allen_id]
        while stack:
            cur = stack.pop()
            out.append(cur)
            stack.extend(self.flat[cur].children)
        return out

    def path_string(self, key: int | str) -> str:
        return "/".join(s.acronym for s in reversed(self.ancestors(key)))


class AnnotationIndex:
    """Voxel -> structure lookup for one annotation volume."""

    def __init__(self, path):
        self.array, self.header = read_nrrd(path)
        self.spacing = spacing_um(self.header)
        self.shape = self.array.shape

    def voxel_of(self, ap_um: float, dv_um: float, ml_um: float) -> tuple[int, int, int]:
        return (
            int(ap_um // self.spacing[0]),
            int(dv_um // self.spacing[1]),
            int(ml_um // self.spacing[2]),
        )

    def label_at(self, ap_um: float, dv_um: float, ml_um: float) -> int:
        ap, dv, ml = self.voxel_of(ap_um, dv_um, ml_um)
        if not (0 <= ap < self.shape[0] and 0 <= dv < self.shape[1] and 0 <= ml < self.shape[2]):
            raise ValueError("coordinate outside the annotation volume")
        return int(self.array[ap, dv, ml])

    def label_stats(self, slab: int = 64) -> dict[int, dict]:
        """Voxel count and centroid per label, in voxel units.

        Processed in AP slabs (bincount with weights) so peak memory stays
        near one slab instead of a full float64 copy of the volume.
        """
        n_bins = int(self.array.max()) + 1
        counts = np.zeros(n_bins, dtype=np.int64)
        sums = [np.zeros(n_bins, dtype=np.float64) for _ in range(3)]
        ap_grid = np.arange(self.shape[0], dtype=np.float32)
        dv_grid = np.arange(self.shape[1], dtype=np.float32)
        ml_grid = np.arange(self.shape[2], dtype=np.float32)
        dv_full = np.tile(np.repeat(dv_grid, self.shape[2]), slab).astype(np.float32)
        for a0 in range(0, self.shape[0], slab):
            a1 = min(a0 + slab, self.shape[0])
            block = self.array[a0:a1]
            flat = block.reshape(-1).astype(np.int64)
            counts += np.bincount(flat, minlength=n_bins)
            rows = a1 - a0
            w_ap = np.repeat(ap_grid[a0:a1], self.shape[1] * self.shape[2])
            sums[0] += np.bincount(flat, weights=w_ap.astype(np.float64), minlength=n_bins)
            del w_ap
            w_dv = dv_full[: rows * self.shape[1] * self.shape[2]]
            sums[1] += np.bincount(flat, weights=w_dv.astype(np.float64), minlength=n_bins)
            sums[2] += np.bincount(flat, weights=np.tile(ml_grid, rows * self.shape[1]).astype(np.float64), minlength=n_bins)
        out = {}
        for lab in np.nonzero(counts)[0]:
            lab = int(lab)
            n = int(counts[lab])
            out[lab] = {
                "n_voxels": n,
                "centroid_vox": tuple(float(sums[k][lab]) / n for k in range(3)),
            }
        return out

    def downsample(self, factor: int) -> np.ndarray:
        """Nearest-voxel subsample (used for the fast 100 um query index)."""
        return self.array[::factor, ::factor, ::factor]
