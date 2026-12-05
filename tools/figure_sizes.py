#!/usr/bin/env python3
"""Give every Resources figure its pixel size, so the page reserves the space before the image loads.

    python3 tools/figure_sizes.py        # run after adding or redrawing a figure in img/resources/

Without width and height the browser does not know how tall a lazy-loaded figure will be, so
a link to an anchor such as /resources/#palette lands in the wrong place once the figures above
it load. This script
  - writes _data/figure_sizes.yml (file name -> [width, height]), used by resources.html for the
    figures named in _data/resources.yml, and
  - sets width="..." height="..." on every <img> in _includes/*.html that points to img/resources/.
The CSS keeps the figures fluid (width: 100%; height: auto); the attributes only fix the ratio.
Reads PNG headers with the standard library only. Not published (tools/ is excluded).
"""
import pathlib
import re
import struct

ROOT = pathlib.Path(__file__).resolve().parent.parent
IMG = ROOT / "img" / "resources"


def png_size(path):
    with open(path, "rb") as f:
        head = f.read(24)
    if head[:8] != b"\x89PNG\r\n\x1a\n":
        raise SystemExit(f"not a PNG: {path}")
    return struct.unpack(">II", head[16:24])


sizes = {p.name: png_size(p) for p in sorted(IMG.glob("*.png"))}
lines = ["# Pixel size of each figure in img/resources/ (written by tools/figure_sizes.py; do not edit by hand)."]
lines += [f"{name}: [{w}, {h}]" for name, (w, h) in sizes.items()]
(ROOT / "_data" / "figure_sizes.yml").write_text("\n".join(lines) + "\n", encoding="utf-8")

tag = re.compile(r'<img\b[^>]*?img/resources/([\w.-]+\.png)"[^>]*>')
changed = 0
for inc in sorted((ROOT / "_includes").glob("*.html")):
    text = inc.read_text(encoding="utf-8")

    def fix(m):
        name = m.group(1)
        if name not in sizes:
            raise SystemExit(f"{inc.name}: {name} not found in img/resources/")
        w, h = sizes[name]
        t = re.sub(r'\s(width|height)="\d+"', "", m.group(0))
        return t.replace("<img ", f'<img width="{w}" height="{h}" ', 1)

    new = tag.sub(fix, text)
    if new != text:
        inc.write_text(new, encoding="utf-8")
        changed += 1
print(f"{len(sizes)} figures measured; _data/figure_sizes.yml written; {changed} include files updated")
