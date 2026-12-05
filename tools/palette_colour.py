"""Colour maths shared by palette_retune.py and palette_docs.py (not published).

sRGB (IEC 61966-2-1) <-> CIE L*a*b* (D65), WCAG 2.x relative luminance and contrast,
colour-vision-deficiency simulation with the Machado et al. (2009) matrices at full
severity (applied in linear RGB), CIEDE2000 colour difference via scikit-image.

    Machado, G. M., Oliveira, M. M., & Fernandes, L. A. F. (2009). A physiologically-based
    model for simulation of color vision deficiency. IEEE TVCG, 15(6), 1291-1298.
    https://doi.org/10.1109/TVCG.2009.113
    Sharma, G., Wu, W., & Dalal, E. N. (2005). The CIEDE2000 color-difference formula.
    Color Research & Application, 30(1), 21-30. https://doi.org/10.1002/col.20070
"""
import itertools

import numpy as np
from skimage.color import deltaE_ciede2000

M = np.array([[0.4124564, 0.3575761, 0.1804375],
              [0.2126729, 0.7151522, 0.0721750],
              [0.0193339, 0.1191920, 0.9503041]])
MI = np.linalg.inv(M)
WP = M @ np.ones(3)

# Machado et al. (2009), severity 1.0 (dichromacy); same values as colorspacious.
MACHADO = {
    "protanopia": np.array([[0.152286, 1.052583, -0.204868],
                            [0.114503, 0.786281, 0.099216],
                            [-0.003882, -0.048116, 1.051998]]),
    "deuteranopia": np.array([[0.367322, 0.860646, -0.227968],
                              [0.280085, 0.672501, 0.047413],
                              [-0.011820, 0.042940, 0.968881]]),
    "tritanopia": np.array([[1.255528, -0.076749, -0.178779],
                            [-0.078411, 0.930809, 0.147602],
                            [0.004733, 0.691367, 0.303900]]),
}
VISION = ["normal", "deuteranopia", "protanopia", "tritanopia"]


def hex2rgb(h):
    h = h.lstrip("#")
    return np.array([int(h[i:i + 2], 16) for i in (0, 2, 4)]) / 255.0


def rgb2hex(c):
    c = np.clip(np.round(np.asarray(c, float) * 255), 0, 255).astype(int)
    return "#" + "".join(f"{v:02X}" for v in c)


def to_linear(c):
    c = np.asarray(c, float)
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def from_linear(c):
    c = np.asarray(c, float)
    return np.where(c <= 0.0031308, 12.92 * c, 1.055 * np.abs(c) ** (1 / 2.4) * np.sign(c) - 0.055)


def _f(t):
    d = 6 / 29
    return np.where(t > d ** 3, np.cbrt(t), t / (3 * d * d) + 4 / 29)


def _finv(t):
    d = 6 / 29
    return np.where(t > d, t ** 3, 3 * d * d * (t - 4 / 29))


def rgb2lab(c):
    xyz = to_linear(c) @ M.T / WP
    fx, fy, fz = _f(xyz[..., 0]), _f(xyz[..., 1]), _f(xyz[..., 2])
    return np.stack([116 * fy - 16, 500 * (fx - fy), 200 * (fy - fz)], -1)


def lab2rgb(lab):
    lab = np.asarray(lab, float)
    fy = (lab[..., 0] + 16) / 116
    xyz = np.stack([_finv(fy + lab[..., 1] / 500), _finv(fy), _finv(fy - lab[..., 2] / 200)], -1) * WP
    return from_linear(xyz @ MI.T)


def lch(c):
    L, a, b = rgb2lab(c)
    return L, float(np.hypot(a, b)), float(np.degrees(np.arctan2(b, a)) % 360)


def lch2rgb(L, C, h):
    hr = np.radians(h)
    return lab2rgb(np.stack([np.asarray(L, float), C * np.cos(hr), C * np.sin(hr)], -1))


def luminance(c):
    return float(to_linear(c) @ M[1])


def contrast(c1, c2=(1.0, 1.0, 1.0)):
    l1, l2 = luminance(c1), luminance(np.asarray(c2, float))
    hi, lo = max(l1, l2), min(l1, l2)
    return (hi + 0.05) / (lo + 0.05)


def simulate(rgb, vision):
    rgb = np.asarray(rgb, float)
    if vision == "normal":
        return rgb
    lin = np.clip(to_linear(rgb) @ MACHADO[vision].T, 0, 1)
    return np.clip(from_linear(lin), 0, 1)


def grey(rgb):
    """Neutral grey with the same CIE L* (what a greyscale copy keeps)."""
    L = rgb2lab(rgb)[..., 0]
    return np.clip(lab2rgb(np.stack([L, 0 * L, 0 * L], -1)), 0, 1)


def min_pair(hexes, names, vision):
    """Smallest CIEDE2000 difference among the colours under a vision model, and the pair."""
    lab = rgb2lab(simulate(np.array([hex2rgb(h) for h in hexes]), vision))
    best = (np.inf, None)
    for i, j in itertools.combinations(range(len(hexes)), 2):
        d = float(deltaE_ciede2000(lab[i], lab[j]))
        if d < best[0]:
            best = (d, f"{names[i]} / {names[j]}")
    return best


def min_dL(hexes, names):
    L = rgb2lab(np.array([hex2rgb(h) for h in hexes]))[:, 0]
    best = (np.inf, None)
    for i, j in itertools.combinations(range(len(hexes)), 2):
        d = abs(float(L[i] - L[j]))
        if d < best[0]:
            best = (d, f"{names[i]} / {names[j]}")
    return best


def cmyk(c):
    """Naive RGB -> CMYK (percent), for reference only; print shops convert with an ICC profile."""
    r, g, b = c
    k = 1 - max(r, g, b)
    if k >= 1:
        return 0, 0, 0, 100
    return tuple(int(round(v * 100)) for v in ((1 - r - k) / (1 - k), (1 - g - k) / (1 - k), (1 - b - k) / (1 - k), k))


def hsl(c):
    import colorsys
    h, l, s = colorsys.rgb_to_hls(*c)
    return int(round(h * 360)) % 360, int(round(s * 100)), int(round(l * 100))
