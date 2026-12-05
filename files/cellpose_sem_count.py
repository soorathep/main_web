#!/usr/bin/env python
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Soorathep Kheawhom (SKH Research Group)
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.
"""
cellpose_sem_count.py
Count and size particles in an SEM micrograph.

Cellpose-SAM segments the particles without any training, scikit-image turns the
masks into measurements, and a shape filter keeps only the particles you mean.

Install the requirements once
    pip install cellpose scikit-image pandas matplotlib

Then run
    python cellpose_sem_count.py micrograph.tif \
        --pixel-size 4.88 --crop-bottom 60 --min-circularity 0.7

Outputs, written next to the image
    <stem>_particles.csv   one row per particle
    <stem>_analysis.pdf    outline overlay and size distribution
    <stem>_analysis.png    the same figure at 600 dpi

The first run downloads the Cellpose-SAM model weights, so it needs a network
connection and takes longer than later runs. A GPU is used automatically when one is
available; pass --cpu to force the processor.

Tested with cellpose 4.2.1 (Cellpose-SAM).

Before you trust the numbers
    The model was trained on images of cells, not on SEM particles. Look at the outline
    overlay of every image, and count a few fields by hand to check the result.
    A particle that touches the edge of the image is cut off, so it is measured too small.
    The CSV marks these in the column touches_border; pass --drop-border to leave them out
    of the count and the size distribution.

If you publish numbers from this script, cite the segmentation model
    M. Pachitariu, M. Rariden, C. Stringer, "Cellpose-SAM: superhuman generalization for
    cellular segmentation", bioRxiv (2025). https://doi.org/10.1101/2025.04.28.651001
    C. Stringer, T. Wang, M. Michaelos, M. Pachitariu, "Cellpose: a generalist algorithm for
    cellular segmentation", Nat. Methods 18, 100–106 (2021).
    https://doi.org/10.1038/s41592-020-01018-x
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from cellpose import models, utils
from skimage import io, measure
from skimage.color import rgb2gray

try:
    import labpalette as lp   # labpalette.py from the lab palette downloads, kept in the same folder
    lp.apply()
    C = lp.C
except ImportError:  # palette file not found: fall back to plain matplotlib
    C = {"teal": "#0F6E6B", "amber": "#E29A2D", "graphite": "#333F4A",
         "slate": "#66727C", "sand": "#DFC98F"}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("image", type=Path, help="SEM micrograph (tif, png, jpg)")
    p.add_argument("--pixel-size", type=float, required=True,
                   help="nanometres per pixel, read from the instrument or the scale bar")
    p.add_argument("--crop-bottom", type=int, default=0,
                   help="rows to remove from the bottom, for the instrument info banner")
    p.add_argument("--diameter", type=float, default=None,
                   help="expected particle diameter in pixels; leave unset to let the model decide")
    p.add_argument("--min-area", type=float, default=50.0,
                   help="discard objects smaller than this area in pixels")
    p.add_argument("--min-circularity", type=float, default=0.0,
                   help="keep only particles at or above this circularity, 1.0 being a perfect disc")
    p.add_argument("--drop-border", action="store_true",
                   help="discard particles that touch the edge of the image (after the crop)")
    p.add_argument("--flow-threshold", type=float, default=0.4)
    p.add_argument("--cellprob-threshold", type=float, default=0.0)
    p.add_argument("--cpu", action="store_true", help="use the CPU even when a GPU is available")
    return p.parse_args()


def load_grayscale(path, crop_bottom):
    """Read the micrograph, drop the instrument banner, return a 2-D float array."""
    img = io.imread(path)
    if img.ndim == 3:
        img = rgb2gray(img[..., :3])
    if crop_bottom > 0:
        img = img[:-crop_bottom, :]
    img = img.astype(float)
    rng = img.max() - img.min()
    return (img - img.min()) / rng if rng > 0 else img


def segment(img, args):
    """Run Cellpose-SAM and return the integer label image."""
    model = models.CellposeModel(gpu=not args.cpu)
    masks, _flows, _styles = model.eval(
        img,
        diameter=args.diameter,
        flow_threshold=args.flow_threshold,
        cellprob_threshold=args.cellprob_threshold,
    )
    return masks


def measure_particles(masks, pixel_size_nm, min_area, min_circularity, drop_border=False):
    """One row per particle, in nanometres. Circularity is 4 pi A / P^2.

    touches_border marks a particle whose bounding box reaches the edge of the image;
    with drop_border these particles are removed.
    """
    props = measure.regionprops_table(
        masks,
        properties=("label", "area", "perimeter", "equivalent_diameter_area",
                    "major_axis_length", "minor_axis_length",
                    "eccentricity", "solidity", "centroid", "bbox"),
    )
    df = pd.DataFrame(props)
    h, w = masks.shape                       # a particle at the edge is cut off: its size is too small
    df["touches_border"] = ((df["bbox-0"] == 0) | (df["bbox-1"] == 0) |
                            (df["bbox-2"] == h) | (df["bbox-3"] == w))
    df = df.drop(columns=["bbox-0", "bbox-1", "bbox-2", "bbox-3"])
    df = df[df["area"] >= min_area].copy()

    perim = df["perimeter"].replace(0, np.nan)
    df["circularity"] = 4.0 * np.pi * df["area"] / perim**2
    df["aspect_ratio"] = df["major_axis_length"] / df["minor_axis_length"].replace(0, np.nan)

    # Convert to physical units. Area scales with the square of the pixel size.
    px = pixel_size_nm
    df["area_nm2"] = df["area"] * px**2
    for col in ("equivalent_diameter_area", "major_axis_length", "minor_axis_length", "perimeter"):
        df[col + "_nm"] = df[col] * px

    if min_circularity > 0:
        df = df[df["circularity"] >= min_circularity]
    if drop_border:
        df = df[~df["touches_border"]]

    return df.reset_index(drop=True)


def make_figure(img, masks, df, stem, pixel_size_nm):
    """Left: outlines over the micrograph. Right: size distribution."""
    fig, (ax_img, ax_hist) = plt.subplots(
        1, 2, figsize=(6.93, 2.9), gridspec_kw={"width_ratios": [1.1, 1]}
    )

    ax_img.imshow(img, cmap="gray")
    kept = np.where(np.isin(masks, df["label"]), masks, 0)   # outline only the particles that were counted
    for outline in utils.outlines_list(kept):
        ax_img.plot(outline[:, 0], outline[:, 1], color=C["amber"], linewidth=0.8)
    ax_img.set_xticks([])
    ax_img.set_yticks([])
    ax_img.grid(False)
    ax_img.set_title(f"{len(df)} particles")

    d = df["equivalent_diameter_area_nm"].dropna()
    ax_hist.hist(d, bins=20, color=C["teal"], edgecolor="white", linewidth=0.5)
    ax_hist.axvline(d.mean(), color=C["graphite"], linewidth=1.0, linestyle=(0, (4, 3)))
    ax_hist.set_xlabel("Equivalent diameter / nm")
    ax_hist.set_ylabel("Count")
    ax_hist.set_title(f"mean {d.mean():.0f} nm, SD {d.std():.0f} nm")

    fig.savefig(f"{stem}_analysis.pdf", bbox_inches="tight")
    fig.savefig(f"{stem}_analysis.png", dpi=600, bbox_inches="tight")
    return fig


def main():
    args = parse_args()
    stem = str(args.image.with_suffix(""))

    img = load_grayscale(args.image, args.crop_bottom)
    masks = segment(img, args)
    df = measure_particles(masks, args.pixel_size, args.min_area, args.min_circularity,
                           args.drop_border)

    df.to_csv(f"{stem}_particles.csv", index=False)
    make_figure(img, masks, df, stem, args.pixel_size)

    d = df["equivalent_diameter_area_nm"]
    print(f"particles kept      : {len(df)}")
    if not args.drop_border:
        print(f"touching the edge   : {int(df['touches_border'].sum())} (kept; --drop-border removes them)")
    print(f"equivalent diameter : {d.mean():.1f} +/- {d.std():.1f} nm")
    print(f"circularity         : {df['circularity'].mean():.2f}")
    print(f"written             : {stem}_particles.csv, {stem}_analysis.pdf/.png")


if __name__ == "__main__":
    main()
