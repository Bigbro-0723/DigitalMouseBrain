"""Minimal NRRD reader (raw/gzip, integer and float types).

Only what the Allen CCF annotation volumes need; no third-party dependency.
Axis order is preserved as written in the file (Fortran order), and
``spacing_um`` reports the per-axis voxel size from ``space directions``.
"""
from __future__ import annotations

import gzip
import re

import numpy as np

_DTYPES = {
    ("signed char", 1): "i1",
    ("unsigned char", 1): "u1",
    ("short", 2): "i2",
    ("unsigned short", 2): "u2",
    ("int", 4): "i4",
    ("unsigned int", 4): "u4",
    ("float", 4): "f4",
    ("double", 8): "f8",
}
_BYTES = {"unsigned int": 4, "int": 4, "short": 2, "unsigned short": 2,
          "float": 4, "double": 8, "unsigned char": 1, "signed char": 1}


def read_nrrd(path) -> tuple[np.ndarray, dict]:
    with open(path, "rb") as fh:
        magic = fh.readline().strip()
        if not magic.startswith(b"NRRD"):
            raise ValueError(f"not a NRRD file: {path}")
        header: dict[str, str] = {}
        while True:
            line = fh.readline()
            if line in (b"\n", b"\r\n", b""):
                break
            text = line.decode("latin-1").strip()
            if not text or text.startswith("#"):
                continue
            key, sep, value = text.partition(":=") if ":=" in text else text.partition(":")
            header[key.strip()] = value.strip()
        payload = fh.read()

    enc = header.get("encoding", "raw").lower()
    if enc == "gzip":
        payload = gzip.decompress(payload)
    elif enc != "raw":
        raise ValueError(f"unsupported NRRD encoding: {enc}")

    name = header["type"].lower()
    dtype = np.dtype(("<" if header.get("endian", "little").lower() == "little" else ">") + _DTYPES[(name, _BYTES[name])])
    sizes = tuple(int(s) for s in header["sizes"].split())
    array = np.frombuffer(payload, dtype=dtype, count=int(np.prod(sizes))).reshape(sizes, order="F")
    return array, header


def spacing_um(header: dict) -> tuple[float, ...]:
    raw = header.get("space directions", "")
    out = []
    for vec in re.findall(r"\(([^)]*)\)", raw):
        parts = [float(p) for p in vec.split(",") if p.strip()]
        out.append(max((abs(p) for p in parts), default=1.0) or 1.0)
    return tuple(out) if out else tuple(1.0 for _ in header["sizes"].split())
