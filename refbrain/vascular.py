"""Parser and geometry for Network.dat-style microvascular networks.

Format (documented by T.W. Secomb, NetFlowV2 README):
    header: box dims (um), tissue grid, outer bound, max segment length,
            max segments per node, number of segments
    segment rows: name type start_node end_node diameter_um flow_nl_min hematocrit
    node rows:    name x_um y_um z_um

Lengths are *not* stored in the file: they are derived as the Euclidean
distance between the two endpoint nodes (straight-line approximation).
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import ids


@dataclass
class Segment:
    seg_key: int
    type_code: int
    node_a: int
    node_b: int
    diameter_um: float

    @property
    def id(self) -> str:
        return ids.segment_id(self.seg_key)

    @property
    def radius_um(self) -> float:
        return self.diameter_um / 2.0


@dataclass
class Node:
    node_key: int
    x: float
    y: float
    z: float

    @property
    def id(self) -> str:
        return ids.node_id(self.node_key)

    @property
    def xyz(self) -> tuple[float, float, float]:
        return (self.x, self.y, self.z)


class VascularNetwork:
    NETWORK_ID = ids.NETWORK_ID

    def __init__(self, path):
        self.path = Path(path)
        self.header: dict = {}
        self.segments: dict[int, Segment] = {}
        self.nodes: dict[int, Node] = {}
        self._parse()
        self._adjacency = self._build_adjacency()
        self._validate()

    # ------------------------------------------------------------------ parse
    def _parse(self):
        lines = self.path.read_text(encoding="latin-1").splitlines()
        self.header["provenance"] = lines[0].strip()
        self.header["box_um"] = tuple(float(v) for v in lines[1].split()[:3])
        self.header["grid"] = tuple(int(v) for v in lines[2].split()[:3])
        self.header["outer_bound_um"] = float(lines[3].split()[0])
        self.header["max_segment_um"] = float(lines[4].split()[0])
        self.header["max_segments_per_node"] = int(lines[5].split()[0])
        self.header["n_segments_declared"] = int(lines[6].split()[0])

        i = 7
        if not lines[i].lower().startswith("segname"):
            raise ValueError("unexpected Network.dat layout: missing segment header")
        i += 1
        while i < len(lines) and "number of nodes" not in lines[i].lower():
            parts = lines[i].split()
            if len(parts) < 5:
                raise ValueError(f"bad segment row: {lines[i]!r}")
            seg = Segment(int(parts[0]), int(parts[1]), int(parts[2]), int(parts[3]), float(parts[4]))
            self.segments[seg.seg_key] = seg
            i += 1
        if i == len(lines):
            raise ValueError("unexpected Network.dat layout: no node-count line")
        self.header["n_nodes_declared"] = int(lines[i].split()[0])
        i += 1
        if not lines[i].lower().startswith("name"):
            raise ValueError("unexpected Network.dat layout: missing node header")
        i += 1
        for line in lines[i:]:
            parts = line.split()
            if len(parts) < 4:
                continue
            node = Node(int(parts[0]), float(parts[1]), float(parts[2]), float(parts[3]))
            self.nodes[node.node_key] = node

    # -------------------------------------------------------------- geometry
    def length_um(self, seg: Segment) -> float:
        a, b = self.nodes[seg.node_a].xyz, self.nodes[seg.node_b].xyz
        return math.dist(a, b)

    def unit_vector(self, seg: Segment) -> tuple[float, float, float]:
        a, b = self.nodes[seg.node_a].xyz, self.nodes[seg.node_b].xyz
        d = math.dist(a, b)
        if d == 0:
            return (0.0, 0.0, 0.0)
        return tuple((b[i] - a[i]) / d for i in range(3))

    def midpoint(self, seg: Segment) -> tuple[float, float, float]:
        a, b = self.nodes[seg.node_a].xyz, self.nodes[seg.node_b].xyz
        return tuple((a[i] + b[i]) / 2.0 for i in range(3))

    def surface_area_um2(self, seg: Segment) -> float:
        return math.pi * seg.diameter_um * self.length_um(seg)

    def volume_um3(self, seg: Segment) -> float:
        r = seg.radius_um
        return math.pi * r * r * self.length_um(seg)

    # ------------------------------------------------------------ topology
    def _build_adjacency(self):
        adj: dict[int, list[tuple[int, int]]] = {k: [] for k in self.nodes}
        for seg in self.segments.values():
            adj.setdefault(seg.node_a, []).append((seg.node_b, seg.seg_key))
            adj.setdefault(seg.node_b, []).append((seg.node_a, seg.seg_key))
        return adj

    def neighbours(self, node_key: int) -> list[dict]:
        return [
            {"node": other, "node_id": ids.node_id(other), "segment": sid, "segment_id": ids.segment_id(sid)}
            for other, sid in self._adjacency.get(node_key, [])
        ]

    def degree(self, node_key: int) -> int:
        return len(self._adjacency.get(node_key, []))

    def boundary_nodes(self) -> list[int]:
        return sorted(k for k in self.nodes if self.degree(k) == 1)

    def outside_nodes(self) -> list[int]:
        box = np.array(self.header["box_um"])
        return sorted(k for k, n in self.nodes.items() if any(abs(c) > float(b) for c, b in zip(n.xyz, box)))

    def _validate(self):
        missing = [s.seg_key for s in self.segments.values() if s.node_a not in self.nodes or s.node_b not in self.nodes]
        if missing:
            raise ValueError(f"segments referencing unknown nodes: {missing[:5]}")
        if len(self.segments) != self.header["n_segments_declared"]:
            raise ValueError("declared segment count does not match parsed rows")
        zero = [s.seg_key for s in self.segments.values() if self.length_um(s) == 0.0]
        if zero:
            raise ValueError(f"zero-length segments: {zero[:5]}")

    # ------------------------------------------------------------- summary
    def summary(self) -> dict:
        lengths = np.array([self.length_um(s) for s in self.segments.values()])
        diams = np.array([s.diameter_um for s in self.segments.values()])
        return {
            "network_id": ids.network_id(self.NETWORK_ID),
            "n_nodes": len(self.nodes),
            "n_segments": len(self.segments),
            "box_um": self.header["box_um"],
            "total_length_um": float(lengths.sum()),
            "length_um": {"min": float(lengths.min()), "median": float(np.median(lengths)),
                          "max": float(lengths.max()), "mean": float(lengths.mean())},
            "diameter_um": {"min": float(diams.min()), "median": float(np.median(diams)),
                            "max": float(diams.max()), "mean": float(diams.mean())},
            "n_boundary_nodes": len(self.boundary_nodes()),
            "n_outside_nodes": len(self.outside_nodes()),
            "n_connected_components": self.n_components(),
        }

    def n_components(self) -> int:
        seen, comps = set(), 0
        for start in self.nodes:
            if start in seen:
                continue
            comps += 1
            stack = [start]
            seen.add(start)
            while stack:
                cur = stack.pop()
                for other, _ in self._adjacency.get(cur, []):
                    if other not in seen:
                        seen.add(other)
                        stack.append(other)
        return comps

    def segment_detail(self, segment_id: str) -> dict:
        seg = self.segments[self._key_of(segment_id)]
        length = self.length_um(seg)
        return {
            "segment_id": seg.id,
            "network_id": ids.network_id(self.NETWORK_ID),
            "seg_key": seg.seg_key,
            "geometry": {
                "length_um": length,
                "radius_um": seg.radius_um,
                "diameter_um": seg.diameter_um,
                "surface_area_um2": self.surface_area_um2(seg),
                "volume_um3": self.volume_um3(seg),
                "midpoint_um": self.midpoint(seg),
                "unit_vector": self.unit_vector(seg),
            },
            "nodes": [
                {"node_id": ids.node_id(seg.node_a), "xyz_um": self.nodes[seg.node_a].xyz, "degree": self.degree(seg.node_a)},
                {"node_id": ids.node_id(seg.node_b), "xyz_um": self.nodes[seg.node_b].xyz, "degree": self.degree(seg.node_b)},
            ],
            "adjacent_segments": sorted(
                {sid for n in (seg.node_a, seg.node_b) for sid in [s for _, s in self._adjacency[n]] if sid != seg.seg_key}
            ),
        }

    @staticmethod
    def _key_of(segment_id: str) -> int:
        key = segment_id.rsplit(":", 1)[-1]
        return int(key)
