"""Copy the built pages into docs/ so GitHub Pages can serve them.

Run:  python scripts/publish_web.py

GitHub Pages' "Deploy from a branch" only offers two folders: `/ (root)` and
`/docs`.  Publishing into `docs/` is therefore the only supported way to keep
the pages out of the repository root without switching to an Actions workflow.

Writes: docs/index.html                  (byte-identical copy of data/derived/demo.html)
        docs/brain3d.html                (structure + inferred vessels, one page)
        docs/whole_brain_montage.png     (three-view PNG the nav links to)
        docs/.nojekyll                   (stop Jekyll from touching the HTML)
"""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "data" / "derived" / "demo.html"
DOCS = ROOT / "docs"
EXTRA = ("brain3d.html", "whole_brain_montage.png")


def main() -> int:
    if not SRC.exists():
        print(f"missing {SRC}\nrun: python -m refbrain.cli demo", file=sys.stderr)
        return 1
    DOCS.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(SRC, DOCS / "index.html")
    (DOCS / ".nojekyll").write_text("", encoding="utf-8")
    print(f"wrote docs/index.html ({(DOCS / 'index.html').stat().st_size/1e6:.2f} MB)")
    missing = []
    for name in EXTRA:
        src = ROOT / "data" / "derived" / name
        if not src.exists():
            missing.append(name)
            continue
        shutil.copyfile(src, DOCS / name)
        print(f"  copied docs/{name} ({(DOCS / name).stat().st_size/1e6:.2f} MB)")
    if missing:
        print("missing build products: " + ", ".join(missing), file=sys.stderr)
        print("  brain3d.html            -> python scripts/build_3d.py", file=sys.stderr)
        print("  whole_brain_montage.png -> python -m refbrain.cli atlas --png --slices 12",
              file=sys.stderr)
    print("GitHub Pages -> Settings -> Pages -> branch: main, folder: /docs")
    print("Pages URL: https://<user>.github.io/<repo>/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
