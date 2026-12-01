#!/usr/bin/env python
"""Fig. S11: O-O and O-H radial distribution functions under implicit
confinement at 300, 750, 1000 and 1250 K.
Rows: g_OO(r), g_OH(r).  Columns: 100 GPa (c-fSq-BI), 300 and 500 GPa (a-Rh-BI).

Input: data/rdf_{OO,OH}_P<P>GPa.csv (columns r_A, g_300K, g_750K, g_1000K, g_1250K).
Output: FigS11.pdf + FigS11.png (300 dpi).
    python make_figS11.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent

PRESSURES = [100, 300, 500]
PHASES = {100: "c-fSq-BI", 300: "a-Rh-BI", 500: "a-Rh-BI"}
TEMPS = [300, 750, 1000, 1250]
COLORS = {300: "#1f4e79", 750: "#1b9e77", 1000: "#d8a31a", 1250: "#b24a3a"}
XMIN, XMAX = 0.5, 7.0

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "dejavuserif",
    "axes.labelsize": 22,
    "xtick.labelsize": 18,
    "ytick.labelsize": 18,
    "axes.linewidth": 1.6,
    "lines.linewidth": 3.2,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.major.size": 7,
    "ytick.major.size": 7,
    "xtick.major.width": 1.4,
    "ytick.major.width": 1.4,
    "legend.frameon": False,
})


def load(pair, P):
    a = np.loadtxt(HERE / "data" / f"rdf_{pair}_P{P}GPa.csv", delimiter=",", skiprows=1)
    return a[:, 0], {T: a[:, i + 1] for i, T in enumerate(TEMPS)}


def main():
    ncols = len(PRESSURES)
    fig, axes = plt.subplots(2, ncols, figsize=(4.0 * ncols, 6.4),
                             sharex=True, sharey="row", constrained_layout=True)

    for j, P in enumerate(PRESSURES):
        ax_oo, ax_oh = axes[0, j], axes[1, j]
        r, g_oo = load("OO", P)
        r_oh, g_oh = load("OH", P)
        for T in TEMPS:
            ax_oo.plot(r, g_oo[T], color=COLORS[T], label=f"{T} K")
            ax_oh.plot(r_oh, g_oh[T], color=COLORS[T])

        # pressure + phase label, upper right of the g_OH panel
        ax_oh.text(0.95, 0.95, f"{P} GPa", transform=ax_oh.transAxes,
                   ha="right", va="top", fontsize=19, fontweight="bold")
        ax_oh.text(0.95, 0.85, PHASES[P], transform=ax_oh.transAxes,
                   ha="right", va="top", fontsize=17, style="italic")

    axes[0, 0].set_ylabel(r"$g_{\mathrm{OO}}(r)$")
    axes[1, 0].set_ylabel(r"$g_{\mathrm{OH}}(r)$")
    fig.supxlabel(r"$r$ ($\mathrm{\AA}$)", fontsize=22)

    for ax in axes.ravel():
        ax.set_xlim(XMIN, XMAX)
        ax.set_ylim(bottom=0)
        ax.tick_params(direction="in", top=True, right=True)
    for row in (0, 1):
        top = axes[row, 0].get_ylim()[1]
        axes[row, 0].set_ylim(0, 1.12 * top)

    axes[0, -1].legend(loc="upper right", fontsize=15)
    fig.set_constrained_layout_pads(w_pad=0.04, h_pad=0.04, wspace=0.03, hspace=0.03)

    for ext in ("pdf", "png"):
        out = HERE / f"FigS11.{ext}"
        fig.savefig(out, dpi=300)
        print(f"Saved {out}")


if __name__ == "__main__":
    main()
