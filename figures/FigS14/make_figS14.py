#!/usr/bin/env python
"""Fig. S14: nearest-neighbour O-O distance under explicit diamond-anvil
confinement, in-plane (filled, solid) and out-of-plane (open, dashed), at
300-1250 K, with the 0 K PBE d_OO of bulk ice X for comparison.

Input: data/dOO_explicit_<T>K.txt, data/dOO_ice_X_PBE_0K.txt.
Output: FigS14.pdf + FigS14.png (1200 dpi).
    python make_figS14.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
TEMPERATURES_K = [300, 750, 1000, 1250]
MAX_PRESSURE_GPA = 600            # highest pressure run at all four temperatures
REFERENCE_RANGE_GPA = (100, 600)
REFERENCE_LABEL = "Ice X, PBE (0 K)\nDOI: 10.1038/s41467-022-32374-1"

# ---- style (shared by Figs. S14-S16) ----
CM = 1.0 / 2.54
FIG_W_CM, FIG_H_CM = 8.0, 6.5
LEFT_CM, RIGHT_CM, BOTTOM_CM, TOP_CM = 1.35, 0.20, 0.95, 0.20
LINEWIDTH, MARKERSIZE, CAPSIZE = 1.45, 3.8, 1.6
COLORS = {300: "#1f4e79", 750: "#1b9e77", 1000: "#d8a31a", 1250: "#b24a3a"}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],     # as in the SI (ships with matplotlib)
    "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.size": 7.2,
    "axes.labelsize": 8.2,
    "legend.fontsize": 6.8,
    "xtick.labelsize": 7.4,
    "ytick.labelsize": 7.4,
    "axes.linewidth": 0.85,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.major.size": 3.2,
    "ytick.major.size": 3.2,
    "xtick.major.width": 0.85,
    "ytick.major.width": 0.85,
    "lines.linewidth": LINEWIDTH,
    "lines.markersize": MARKERSIZE,
    "legend.frameon": False,
})


def new_figure():
    fig = plt.figure(figsize=(FIG_W_CM * CM, FIG_H_CM * CM))
    ax = fig.add_axes([LEFT_CM / FIG_W_CM, BOTTOM_CM / FIG_H_CM,
                       (FIG_W_CM - LEFT_CM - RIGHT_CM) / FIG_W_CM,
                       (FIG_H_CM - BOTTOM_CM - TOP_CM) / FIG_H_CM])
    return fig, ax


def style_axes(ax):
    ax.tick_params(which="both", direction="in", top=True, right=True, width=0.85)
    ax.tick_params(which="major", length=3.2)
    for spine in ax.spines.values():
        spine.set_linewidth(0.85)


# ---- data ----
def load(T):
    """Columns: P, T, d_in, d_in_err, d_out, d_out_err, ... (block averages)."""
    d = np.loadtxt(DATA / f"dOO_explicit_{T}K.txt", ndmin=2)
    d = d[d[:, 0] <= MAX_PRESSURE_GPA]
    d = d[np.argsort(d[:, 0])]
    return dict(P=d[:, 0], d_in=d[:, 2], d_in_err=d[:, 3], d_out=d[:, 4], d_out_err=d[:, 5])


def load_reference():
    """Rows 'P  a_cubic  d_OO  branch' of the ice X table (other lines are text)."""
    P, d = [], []
    for line in (DATA / "dOO_ice_X_PBE_0K.txt").read_text().splitlines():
        parts = line.split(maxsplit=3)
        if len(parts) < 3:
            continue
        try:
            p, dist = float(parts[0]), float(parts[2])
        except ValueError:
            continue
        P.append(p)
        d.append(dist)
    P, d = np.array(P), np.array(d)
    keep = (P >= REFERENCE_RANGE_GPA[0]) & (P <= REFERENCE_RANGE_GPA[1])
    order = np.argsort(P[keep])
    return P[keep][order], d[keep][order]


def main():
    fig, ax = new_figure()
    ref_style = dict(color="black", ls=(0, (6, 2, 1, 2)), lw=1.2, marker="D", ms=3.2,
                     mfc="black", mec="black")
    ref = Line2D(*load_reference(), label=REFERENCE_LABEL, **ref_style)
    ax.add_line(ref)
    ref.set_zorder(8)

    for T in TEMPERATURES_K:
        d, c = load(T), COLORS[T]
        ax.errorbar(d["P"], d["d_in"], yerr=d["d_in_err"], fmt="o-", lw=LINEWIDTH,
                    ms=MARKERSIZE, capsize=CAPSIZE, color=c, mfc=c, mec="black",
                    mew=0.35, zorder=6)
        ax.errorbar(d["P"], d["d_out"], yerr=d["d_out_err"], fmt="o--", lw=LINEWIDTH,
                    ms=MARKERSIZE, capsize=CAPSIZE, color=c, mfc="white", mec=c,
                    mew=0.9, zorder=5)

    ax.set_xlabel("Pressure (GPa)")
    ax.set_ylabel(r"$d_{\mathrm{OO}}$ (Å)")

    # legends: temperature (colour) + reference, and in/out-of-plane (line style)
    t_handles = [Line2D([], [], label=REFERENCE_LABEL, **ref_style)] + [
        Line2D([], [], color=COLORS[T], lw=LINEWIDTH, label=f"{T} K") for T in TEMPERATURES_K]
    s_handles = [
        Line2D([], [], color="0.3", lw=LINEWIDTH, ls="-", marker="o", ms=MARKERSIZE,
               mfc="0.3", mec="black", mew=0.35, label="in-plane"),
        Line2D([], [], color="0.3", lw=LINEWIDTH, ls="--", marker="o", ms=MARKERSIZE,
               mfc="white", mec="0.3", mew=0.9, label="out-of-plane"),
    ]
    leg = ax.legend(handles=t_handles, loc="upper right", handlelength=1.5,
                    labelspacing=0.18, borderaxespad=0.4)
    ax.add_artist(leg)
    ax.legend(handles=s_handles, loc="lower left", handlelength=2.2,
              labelspacing=0.18, borderaxespad=0.4)
    style_axes(ax)

    for ext in ("pdf", "png"):
        out = HERE / f"FigS14.{ext}"
        fig.savefig(out, dpi=1200)
        print(f"Saved {out}")


if __name__ == "__main__":
    main()
