#!/usr/bin/env python
"""Fig. S8: free energy F(delta) - F_min along the proton-transfer coordinate
delta = d(H,O1) - d(H,O2) at T = 1250 K, with a sketch of delta in (b).
  (a) 100 GPa, c-fSq-BI   (b) 300 GPa, a-Rh-BI   (c) 500 GPa, a-Rh-BI

Input: data/F_delta_<P>GPa_1250K.csv.  Output: FigS8.pdf + FigS8.png (300 dpi).
    python make_figS8.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
import numpy as np

HERE = Path(__file__).resolve().parent
PANELS = [(100, "c-fSq-BI"), (300, "a-Rh-BI"), (500, "a-Rh-BI")]   # (P in GPa, phase)
SKETCH_PANEL = 1                          # panel (b)
SKETCH_RECT = [0.23, 0.37, 0.54, 0.62]    # inset (x0, y0, w, h) in axes fraction

LABELSIZE = 18
TICKLABELSIZE = 14
AXIS_LINEWIDTH = 1.4
TICK_WIDTH = 1.3
LINE_COLOR = "#1f5aa8"
O_COLOR = "#d62728"
H_COLOR = "#f2f2f2"

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "dejavuserif",
    "axes.linewidth": AXIS_LINEWIDTH,
    "axes.labelsize": LABELSIZE,
    "xtick.labelsize": TICKLABELSIZE,
    "ytick.labelsize": TICKLABELSIZE,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "savefig.bbox": "tight",
})


def style_axes(ax):
    ax.tick_params(which="both", direction="in", top=True, right=True, width=TICK_WIDTH)
    ax.tick_params(which="major", length=6.5)
    ax.tick_params(which="minor", length=3.5)
    for s in ax.spines.values():
        s.set_linewidth(AXIS_LINEWIDTH)


def load(p):
    a = np.loadtxt(HERE / "data" / f"F_delta_{p}GPa_1250K.csv", delimiter=",", skiprows=1)
    return a[:, 0], a[:, 1]


def atom(ax, xy, r, color, label=None, fs=11, z=5):
    ax.add_patch(Circle(xy, r, fc=color, ec="k", lw=1.2, zorder=z))
    if label:
        ax.text(*xy, label, ha="center", va="center", fontsize=fs, zorder=z + 1)


def dim_arrow(ax, x0, x1, y, text, text_dy):
    ax.add_patch(FancyArrowPatch((x0, y), (x1, y), arrowstyle="<|-|>",
                                 mutation_scale=8, lw=1.0, color="k", zorder=3))
    for x in (x0, x1):
        ax.plot([x, x], [y - 0.07, y + 0.07], color="k", lw=0.8, zorder=3)
    ax.text(0.5 * (x0 + x1), y + text_dy, text, ha="center",
            va="bottom" if text_dy > 0 else "top", fontsize=11)


def delta_sketch(ax):
    """O1 ... H ... O2 along the bond with d1, d2 dimension lines."""
    xO1, xO2, xH, y = 0.0, 2.6, 0.95, 0.0
    ax.plot([xO1, xO2], [y, y], color="0.4", lw=1.2, ls=(0, (3, 2)), zorder=1)
    atom(ax, (xO1, y), 0.32, O_COLOR, r"O$_1$", fs=10)
    atom(ax, (xO2, y), 0.32, O_COLOR, r"O$_2$", fs=10)
    atom(ax, (xH, y), 0.18, H_COLOR, "H", fs=9)
    dim_arrow(ax, xO1, xH, -0.55, r"$d(\mathrm{H,O_1})$", -0.10)
    dim_arrow(ax, xH, xO2, 0.55, r"$d(\mathrm{H,O_2})$", 0.10)
    ax.text(1.3, -1.35, r"$\delta = d(\mathrm{H,O_1}) - d(\mathrm{H,O_2})$",
            ha="center", va="top", fontsize=11)
    ax.set_xlim(-0.45, 3.05)
    ax.set_ylim(-1.75, 1.1)
    ax.set_aspect("equal")
    ax.axis("off")


def main():
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.2))
    fig.subplots_adjust(wspace=0.28)
    for i, (ax, (p, phase)) in enumerate(zip(axes, PANELS)):
        x, F = load(p)
        ax.plot(x, F, lw=2.4, color=LINE_COLOR, zorder=2)
        ax.set_xlabel(r"$\delta$ ($\mathrm{\AA}$)")
        if i == 0:
            ax.set_ylabel(r"$F(\delta) - F_{\min}$ (eV)")
        ax.set_ylim(0, np.nanmax(F) * 1.06)
        style_axes(ax)
        ax.set_title(f"$\\mathbf{{({'abc'[i]})}}$  {p} GPa, {phase}", fontsize=15, pad=10)
        if i == SKETCH_PANEL:
            ins = ax.inset_axes(SKETCH_RECT, zorder=4)
            ins.patch.set_alpha(0.0)
            delta_sketch(ins)
    for ext in ("pdf", "png"):
        out = HERE / f"FigS8.{ext}"
        fig.savefig(out, dpi=300)
        print(f"Saved {out}")


if __name__ == "__main__":
    main()
