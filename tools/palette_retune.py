"""How palette v2.0 was found, and a check of the current values (not published).

    python tools/palette_retune.py --check      # evaluate files/labpalette.py (seconds)
    python tools/palette_retune.py --search     # re-run the search (several minutes)

Constraints (v2.0): teal, graphite and sand fixed; amber within 6 degrees of its v1.0
hue angle, rust, skyblue, sage and plum within 10 degrees with chroma at most C* 55;
each of the six data colours (teal to plum) at least 3:1 contrast against white.
Objective: maximise the weakest of the following, each divided by its v1.0 value:
smallest CIEDE2000 difference among the first 4, first 6 and all 8 colours under
normal vision and simulated deuteranopia, protanopia and tritanopia (Machado et al.
2009, full severity), and the smallest greyscale difference ΔL* in the same sets;
a small penalty keeps each colour close to v1.0.

The v2.0 values came from differential evolution (scipy, seed 12, population 25,
500 generations) followed by a small lightness refinement of amber, skyblue and sage
for a contrast margin (amber 3.04:1 instead of 3.00:1). A re-run with another scipy
version may land on a slightly different optimum; check it with --check before use.
"""
import argparse
import importlib.util
import itertools
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import palette_colour as pc  # noqa: E402
from skimage.color import deltaE_ciede2000  # noqa: E402

NAMES = ["teal", "amber", "rust", "skyblue", "sage", "plum", "graphite", "sand"]
V1 = ["#0F6E6B", "#E29A2D", "#BE654C", "#5A91BE", "#83A462", "#995A90", "#333F4A", "#DFC98F"]
FREE = [1, 2, 3, 4, 5]
HTOL = np.array([6, 10, 10, 10, 10])
CCAP = np.array([90, 55, 55, 55, 55])
V1_RGB = np.array([pc.hex2rgb(h) for h in V1])
V1_LAB = pc.rgb2lab(V1_RGB)
V1_H = np.degrees(np.arctan2(V1_LAB[:, 2], V1_LAB[:, 1])) % 360
PAIRS = list(itertools.combinations(range(8), 2))


def metrics(rgb):
    out = {}
    for v in pc.VISION:
        lab = pc.rgb2lab(pc.simulate(rgb, v))
        a, b = zip(*PAIRS)
        d = deltaE_ciede2000(lab[list(a)], lab[list(b)])
        D = np.full((8, 8), np.inf)
        D[list(a), list(b)] = d
        for n in (4, 6, 8):
            out[(n, v)] = D[:n, :n].min()
    L = pc.rgb2lab(rgb)[:, 0]
    for n in (4, 6, 8):
        out[(n, "grey")] = min(abs(L[i] - L[j]) for i, j in itertools.combinations(range(n), 2))
    return out


TARGET = {n: {k: metrics(V1_RGB)[(n, k)] for k in pc.VISION + ["grey"]} for n in (4, 6, 8)}
TARGET[8]["normal"] = 12.0          # v1.0 limited by amber / sand, a fill colour


def max_chroma(L, h, cap=90.0):
    lo, hi = np.zeros_like(L), np.full_like(L, cap)
    for _ in range(22):
        mid = (lo + hi) / 2
        c = pc.lch2rgb(L, mid, h)
        ok = np.all((c >= -1e-6) & (c <= 1 + 1e-6), axis=-1)
        lo, hi = np.where(ok, mid, lo), np.where(ok, hi, mid)
    return lo


def build(x):
    L, h = x[0:5], V1_H[FREE] + x[5:10] * HTOL
    C = np.minimum(x[10:15] * max_chroma(L, h), CCAP)
    rgb = V1_RGB.copy()
    rgb[FREE] = np.clip(np.round(pc.lch2rgb(L, C, h) * 255), 0, 255) / 255
    return rgb


def score(x):
    rgb = build(x)
    cw = np.array([pc.contrast(c) for c in rgb[:6]])
    pen = np.sum(np.clip(3.0 - cw, 0, None)) * 50
    m = metrics(rgb)
    r = np.array([m[(n, k)] / t for n, tk in TARGET.items() for k, t in tk.items()])
    soft = -np.log(np.mean(np.exp(-8 * r))) / 8
    drift = deltaE_ciede2000(pc.rgb2lab(rgb[FREE]), V1_LAB[FREE]).mean()
    return -(r.min() + 0.3 * soft) + pen + 0.012 * drift


def report(hexes, label):
    rgb = np.array([pc.hex2rgb(h) for h in hexes])
    m = metrics(rgb)
    print(label)
    for n_, h in zip(NAMES, hexes):
        L, C, hue = pc.lch(pc.hex2rgb(h))
        print(f"  {n_:9s} {h}  L* {L:5.1f}  C* {C:5.1f}  h {hue:5.1f}  contrast {pc.contrast(pc.hex2rgb(h)):.2f}:1")
    for n in (4, 6, 8):
        print(f"  {n} colours: " + "  ".join(f"{k} {m[(n, k)]:.1f}" for k in pc.VISION + ["grey"]))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="evaluate v1.0 and the values in files/labpalette.py")
    ap.add_argument("--search", action="store_true", help="re-run the differential-evolution search")
    a = ap.parse_args()
    spec = importlib.util.spec_from_file_location("labpalette", HERE.parent / "files" / "labpalette.py")
    lp = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(lp)
    report(V1, "v1.0")
    report(lp.CATEGORICAL, f"labpalette.py v{lp.__version__}")
    if a.search:
        from scipy.optimize import differential_evolution
        bounds = [(57, 61.5)] + [(29, 61.5)] * 4 + [(-1, 1)] * 5 + [(0.85, 1.0)] + [(0.4, 1.0)] * 4
        res = differential_evolution(score, bounds, seed=12, popsize=25, maxiter=500, tol=1e-8, polish=False)
        report([pc.rgb2hex(c) for c in build(res.x)], "search result (before the lightness refinement)")
