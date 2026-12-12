"""Download the three v0.1 inputs (no API key, ~34 MB total).

Run:  python scripts/fetch_data.py [--force]
Writes data/raw/* and data/derived/manifest.json (sha256 of every input).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
DERIVED = ROOT / "data" / "derived"

SOURCES = [
    {
        "file": "allen_ccf2017_structure_graph.json",
        "url": "http://api.brain-map.org/api/v2/structure_graph_download/1.json",
        "name": "Allen CCF 2017 structure ontology",
        "version": "structure_graph_download/1",
        "license": "Allen Institute Terms of Use",
        "license_url": "https://alleninstitute.org/terms-of-use",
        "species": "Mus musculus",
    },
    {
        "file": "annotation_10.nrrd",
        "url": "https://download.alleninstitute.org/informatics-archive/current-release/mouse_ccf/annotation/ccf_2017/annotation_10.nrrd",
        "name": "Allen CCF 2017 annotation volume (10 um)",
        "version": "ccf_2017/annotation_10",
        "license": "Allen Institute Terms of Use",
        "license_url": "https://alleninstitute.org/terms-of-use",
        "species": "Mus musculus",
    },
    {
        "file": "Boas2014_brain_network.dat",
        "url": "https://raw.githubusercontent.com/secomb/AddNetworkBdySegs/master/Network.dat",
        "name": "Microvascular network traced from a Boas-lab two-photon stack",
        "version": "AddNetworkBdySegs@master",
        "license": "unspecified in repository (author asks acknowledgement, non-commercial); see NetFlowV2 README",
        "license_url": "https://github.com/secomb/NetFlowV2/blob/master/README.md",
        "species": "Mus musculus (inferred)",
    },
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(url: str, dest: Path):
    print(f"  GET {url}")
    req = urllib.request.Request(url, headers={"User-Agent": "refbrain/0.1"})
    with urllib.request.urlopen(req, timeout=600) as fh, open(dest, "wb") as out:
        total = 0
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            out.write(chunk)
            total += len(chunk)
    print(f"  saved {dest.name} ({total/1e6:.2f} MB)")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true", help="re-download even if the file exists")
    args = ap.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    DERIVED.mkdir(parents=True, exist_ok=True)
    manifest = []
    for src in SOURCES:
        dest = RAW / src["file"]
        if args.force or not dest.exists():
            download(src["url"], dest)
        else:
            print(f"  cached {dest.name} ({dest.stat().st_size/1e6:.2f} MB)")
        manifest.append({**src, "bytes": dest.stat().st_size, "sha256": sha256(dest)})
    (DERIVED / "manifest.json").write_text(json.dumps(manifest, indent=2))
    print(f"\nmanifest written to {DERIVED / 'manifest.json'}")
    for m in manifest:
        print(f"  {m['file']:38s} {m['bytes']/1e6:7.2f} MB  {m['sha256'][:16]}…")
    return 0


if __name__ == "__main__":
    sys.exit(main())
