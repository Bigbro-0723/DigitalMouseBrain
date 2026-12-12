"""Copy the demo page to web/ as index.html so it can be served by GitHub Pages.

Run:  python scripts/publish_web.py
Writes: web/index.html  (a byte-identical copy of data/derived/demo.html)
        web/.nojekyll   (stop Jekyll from touching the file)
"""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "data" / "derived" / "demo.html"
WEB = ROOT / "web"


def main() -> int:
    if not SRC.exists():
        print(f"missing {SRC}\nrun: python -m refbrain.cli demo", file=sys.stderr)
        return 1
    WEB.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(SRC, WEB / "index.html")
    (WEB / ".nojekyll").write_text("", encoding="utf-8")
    size = (WEB / "index.html").stat().st_size
    print(f"wrote web/index.html ({size/1e6:.2f} MB)")
    print("GitHub Pages -> Settings -> Pages -> branch: main, folder: /web")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
