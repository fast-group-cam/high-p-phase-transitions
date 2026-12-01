#!/usr/bin/env python
"""Fig. S10: 2D free-energy surface F(delta, r_OO) - F_min of a-Rh-BI at
T = 1250 K and 500 GPa (delta = d(H,O1) - d(H,O2), r_OO = O1-O2 distance).

Input: data/F_delta_rOO_500GPa_1250K.npz.  Output: FigS10.pdf + FigS10.png (300 dpi).
    python make_figS10.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent

LABELSIZE = 18
TICKLABELSIZE = 14
AXIS_LINEWIDTH = 1.4
TICK_WIDTH = 1.3

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "dejavuserif",
    "axes.linewidth": AXIS_LINEWIDTH,
    "axes.labelsize": LABELSIZE,
    "xtick.labelsize": TICKLABELSIZE,
    "ytick.labelsize": TICKLABELSIZE,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.width": TICK_WIDTH,
    "ytick.major.width": TICK_WIDTH,
    "xtick.major.size": 6.5,
    "ytick.major.size": 3.5,
    "savefig.bbox": "tight",
})


def style_axes(ax):
    ax.tick_params(which="both", direction="in", top=True, right=True, width=TICK_WIDTH)
    ax.tick_params(which="major", length=6.5)
    ax.tick_params(which="minor", length=3.5)
    for s in ax.spines.values():
        s.set_linewidth(AXIS_LINEWIDTH)


def main():
    # F2D[i, j]: delta bin i, r_OO bin j (eV, NaN = empty bin)
    z = np.load(HERE / "data" / "F_delta_rOO_500GPa_1250K.npz")
    fig, ax = plt.subplots(figsize=(7.4, 6.0))
    # rasterized: the 120 x 120 map is a single image in the PDF (no seams between cells)
    mesh = ax.pcolormesh(z["delta_edges"], z["roo_edges"], z["F2D"].T,
                         shading="auto", cmap="viridis", rasterized=True)
    cbar = fig.colorbar(mesh, ax=ax)
    cbar.set_label(r"$F(\delta, r_{OO})$ (eV)", fontsize=LABELSIZE - 2)
    cbar.ax.tick_params(labelsize=TICKLABELSIZE)
    ax.set_xlabel(r"$\delta = d(H,O_1) - d(H,O_2)$ ($\mathrm{\AA}$)")
    ax.set_ylabel(r"$r_{OO}$ ($\mathrm{\AA}$)")
    style_axes(ax)
    for ext in ("pdf", "png"):
        out = HERE / f"FigS10.{ext}"
        fig.savefig(out, dpi=300)
        print(f"Saved {out}")


if __name__ == "__main__":
    main()
