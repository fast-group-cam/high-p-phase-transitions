#!/usr/bin/env python
"""Fig. S9: free energy F(phi) - F_min along the azimuthal angle phi of the
O-H bond in the confinement plane at T = 1250 K, with a sketch of phi in (b).
  (a) 100 GPa, c-fSq-BI   (b) 300 GPa, a-Rh-BI   (c) 500 GPa, a-Rh-BI

Input: data/F_phi_<P>GPa_1250K.csv.  Output: FigS9.pdf + FigS9.png (300 dpi).
    python make_figS9.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, Polygon
import numpy as np

HERE = Path(__file__).resolve().parent
PANELS = [(100, "c-fSq-BI"), (300, "a-Rh-BI"), (500, "a-Rh-BI")]   # (P in GPa, phase)
SKETCH_PANEL = 1                          # panel (b)
SKETCH_RECT = [0.32, 0.44, 0.68, 0.56]    # inset (x0, y0, w, h) in axes fraction
SKETCH_YTOP = 1.75                        # y headroom of panel (b) for the sketch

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
    a = np.loadtxt(HERE / "data" / f"F_phi_{p}GPa_1250K.csv", delimiter=",", skiprows=1)
    return a[:, 0], a[:, 1]


def atom(ax, xy, r, color, label=None, fs=11, z=5):
    ax.add_patch(Circle(xy, r, fc=color, ec="k", lw=1.2, zorder=z))
    if label:
        ax.text(*xy, label, ha="center", va="center", fontsize=fs, zorder=z + 1)


def phi_sketch(ax):
    """Oblique 3D view: O-H bond above the confinement (xy) plane, its in-plane
    projection, and the azimuth phi measured from x within that plane."""
    ex, ey, ez = np.array([1.0, -0.20]), np.array([0.48, 0.48]), np.array([0.0, 1.0])
    P = lambda x, y, z: x * ex + y * ey + z * ez  # 3D -> 2D oblique projection

    # confinement plane (shaded parallelogram)
    a, b = 1.35, -0.62          # y extent of the plane
    xa, xb = 1.6, -0.95         # x extent of the plane
    corners = [P(xb, b, 0), P(xa, b, 0), P(xa, a, 0), P(xb, a, 0)]
    ax.add_patch(Polygon(corners, closed=True, fc="#dfe8f5", ec="#7f9cc4",
                         lw=1.0, alpha=0.9, zorder=0))
    ax.text(*P(0.5 * (xa + xb), b + 0.07, 0), r"confinement plane ($xy$)",
            ha="center", va="bottom", fontsize=10, rotation=-11.3,
            rotation_mode="anchor", color="#4a6a99", zorder=1)

    # axes
    for v, lab, off in [((1.4, 0, 0), r"$x$", (0.08, -0.02)),
                        ((0, 1.4, 0), r"$y$", (0.06, 0.05)),
                        ((0, 0, 1.0), r"$z$", (0.0, 0.08))]:
        tip = P(*v)
        ax.add_patch(FancyArrowPatch(P(0, 0, 0), tip, arrowstyle="-|>",
                                     mutation_scale=10, lw=1.1, color="k", zorder=2))
        ax.text(*(tip + np.array(off)), lab, ha="center", va="center", fontsize=14)

    # O-H bond (slightly out of plane) and its projection onto xy
    phi, L, zH = np.deg2rad(45), 1.05, 0.45
    hx, hy = L * np.cos(phi), L * np.sin(phi)
    H2d, foot = P(hx, hy, zH), P(hx, hy, 0)
    O2d = P(0, 0, 0)
    ax.plot(*zip(O2d, foot), color="0.25", lw=1.3, ls=(0, (3, 2)), zorder=3)
    ax.plot(*zip(foot, H2d), color="0.45", lw=1.0, ls=(0, (1.5, 1.5)), zorder=3)
    ax.plot(*zip(O2d, H2d), color="k", lw=2.0, zorder=4)

    # phi arc lying in the xy plane
    t = np.linspace(0, phi, 60)
    r = 0.62
    arc = np.array([P(r * np.cos(tt), r * np.sin(tt), 0) for tt in t])
    ax.plot(arc[:, 0], arc[:, 1], color=LINE_COLOR, lw=1.6, zorder=3)
    ax.add_patch(FancyArrowPatch(arc[-6], arc[-1], arrowstyle="-|>",
                                 mutation_scale=8, color=LINE_COLOR, lw=1.2, zorder=3))
    lab = P(0.85 * np.cos(phi / 2), 0.85 * np.sin(phi / 2), 0)
    ax.text(*lab, r"$\phi$", color=LINE_COLOR, fontsize=17, ha="center", va="center", zorder=5)

    atom(ax, O2d, 0.13, O_COLOR, "O", fs=10, z=6)
    atom(ax, H2d, 0.09, H_COLOR, "H", fs=8, z=6)

    ax.set_xlim(-1.3, 2.3)
    ax.set_ylim(-0.72, 1.15)
    ax.set_aspect("equal")
    ax.axis("off")


def main():
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.2))
    fig.subplots_adjust(wspace=0.28)
    for i, (ax, (p, phase)) in enumerate(zip(axes, PANELS)):
        x, F = load(p)
        ax.plot(x, F, lw=2.4, color=LINE_COLOR, zorder=2)
        ax.set_xlabel(r"$\phi$ (deg)")
        if i == 0:
            ax.set_ylabel(r"$F(\phi) - F_{\min}$ (eV)")
        ax.set_xlim(-180, 180)
        ax.set_xticks([-180, -90, 0, 90, 180])
        ax.set_ylim(0, np.nanmax(F) * (SKETCH_YTOP if i == SKETCH_PANEL else 1.06))
        style_axes(ax)
        ax.set_title(f"$\\mathbf{{({'abc'[i]})}}$  {p} GPa, {phase}", fontsize=15, pad=10)
        if i == SKETCH_PANEL:
            ins = ax.inset_axes(SKETCH_RECT, zorder=4)
            ins.patch.set_alpha(0.0)
            phi_sketch(ins)
    for ext in ("pdf", "png"):
        out = HERE / f"FigS9.{ext}"
        fig.savefig(out, dpi=300)
        print(f"Saved {out}")


if __name__ == "__main__":
    main()
