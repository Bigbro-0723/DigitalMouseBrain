"""Copy the demo page to docs/ as index.html so GitHub Pages can serve it.

Run:  python scripts/publish_web.py

GitHub Pages' "Deploy from a branch" only offers two folders: `/ (root)` and
`/docs`. Publishing into `docs/` is therefore the only supported way to keep the
page out of the repository root without switching to a GitHub Actions workflow.

Writes: docs/index.html  (byte-identical copy of data/derived/demo.html)
        docs/.nojekyll   (stop Jekyll from touching the 6 MB HTML file)
"""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "data" / "derived" / "demo.html"
DOCS = ROOT / "docs"


def main() -> int:
    if not SRC.exists():
        print(f"missing {SRC}\nrun: python -m refbrain.cli demo", file=sys.stderr)
        return 1
    DOCS.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(SRC, DOCS / "index.html")
    (DOCS / ".nojekyll").write_text("", encoding="utf-8")
    size = (DOCS / "index.html").stat().st_size
    print(f"wrote docs/index.html ({size/1e6:.2f} MB)")
    print("GitHub Pages -> Settings -> Pages -> branch: main, folder: /docs")
    print("Pages URL: https://<user>.github.io/<repo>/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
