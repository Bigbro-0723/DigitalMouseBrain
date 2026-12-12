"""Build the inferred whole-brain vasculature page.

Run:  python scripts/build_vessels_3d.py
Writes docs/vessels3d.html (and a copy under data/derived/).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from refbrain import store, vasculature3d  # noqa: E402
from refbrain.bench import Timer, peak_rss_mb  # noqa: E402

DB = ROOT / "data" / "derived" / "refbrain.sqlite"
DERIVED = ROOT / "data" / "derived"


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-mm3", type=float, default=4.0)
    ap.add_argument("--limit", type=int, default=40)
    ap.add_argument("--budget-vessels", type=int, default=40000)
    ap.add_argument("--out", default=str(ROOT / "docs" / "vessels3d.html"))
    args = ap.parse_args(argv)

    if not DB.exists():
        print(f"missing {DB}; run scripts/build_reference.py first", file=sys.stderr)
        return 1
    con = store.connect(DB)
    with Timer() as t:
        report = vasculature3d.build(con, DERIVED, args.out, min_volume_mm3=args.min_mm3,
                                     limit=args.limit, budget_vessels=args.budget_vessels)
    report["wall_s"] = round(t.seconds, 1)
    report["peak_rss_mb"] = round(peak_rss_mb() or -1, 1)
    copy = DERIVED / "vessels3d.html"
    copy.write_bytes(Path(args.out).read_bytes())
    (DERIVED / "vessels3d_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8", newline="\n")
    print(json.dumps({k: v for k, v in report.items() if k != "regions"}, indent=2))
    print("regions:")
    print(f"  {'acronym':12s} {'mm3':>8s} {'nleaf':>6s} {'inlet':>7s} {'tree nl/min':>12s} "
          f"{'radial':>10s} {'cover%':>9s}  {'segs':>5s}")
    for r in report["regions"]:
        print(f"  {r['acronym']:12s} {r['volume_mm3']:8.3f} {r['n_leaf']:6d} "
              f"{r['inlet_diameter_um']:7.2f} {r['tree_flow_nl_min']:12.4f} "
              f"{r['radial_flow_nl_min']:10.2f} {100 * r['coverage_fraction']:8.4f}% "
              f"{r['n_vessels']:5d}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
