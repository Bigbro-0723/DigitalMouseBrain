"""Build the interactive 3D structural page.

Run:  python scripts/build_3d.py
Writes docs/brain3d.html (also copied to data/derived/brain3d.html)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from refbrain import brain3d, store  # noqa: E402
from refbrain.bench import Timer, peak_rss_mb  # noqa: E402

DB = ROOT / "data" / "derived" / "refbrain.sqlite"
DERIVED = ROOT / "data" / "derived"


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--spacing", type=float, default=50.0, help="mesh grid in um (use 50)")
    ap.add_argument("--min-mm3", type=float, default=1.0, help="keep internal faces of structures >= this volume")
    ap.add_argument("--out", default=str(ROOT / "docs" / "brain3d.html"))
    args = ap.parse_args(argv)

    if not DB.exists():
        print(f"missing {DB}; run scripts/build_reference.py first", file=sys.stderr)
        return 1
    con = store.connect(DB)
    with Timer() as t:
        report = brain3d.build(con, DERIVED, args.out, spacing_um=args.spacing,
                              min_volume_mm3=args.min_mm3)
    report["wall_s"] = round(t.seconds, 1)
    report["peak_rss_mb"] = round(peak_rss_mb() or -1, 1)

    copy = DERIVED / "brain3d.html"
    copy.write_bytes(Path(args.out).read_bytes())
    report["copy"] = str(copy)

    (DERIVED / "brain3d_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8", newline="\n")
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
