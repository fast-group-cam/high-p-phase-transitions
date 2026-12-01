#!/usr/bin/env python
"""Fig. S1: DFT vs. MACE parity of the confined-water MACE potential.

  a  energy per water molecule      b  force components
Each panel: square parity plot (train + validation, RMSE per split) on top,
DFT vs. residual below (y-limits symmetric about zero).

Input: data/parity_data.npz.  Output: FigS1.pdf + FigS1.png (600 dpi).
    python make_figS1.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.transforms import blended_transform_factory
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "parity_data.npz"

TRAIN_COLOR = "#d95f02"   # colourblind-safe burnt orange
VALID_COLOR = "#1f5aa8"   # blue
REF_LINE_COLOR = "#555555"

PANEL_SIZE = (6.6, 8.2)   # inches, one panel (parity + residual)
FIG_DPI = 600             # PNG, and the rasterized scatter clouds in the PDF
TICK_WIDTH = 1.3
AXIS_LINEWIDTH = 1.4
MAJOR_TICK_LEN = 6.5
MINOR_TICK_LEN = 3.5

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "dejavuserif",
    "axes.linewidth": AXIS_LINEWIDTH,
    "axes.labelsize": 18,
    "xtick.labelsize": 14,
    "ytick.labelsize": 14,
    "legend.fontsize": 12,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "legend.frameon": False,
    "savefig.bbox": "tight",
})


def style_axes(ax):
    ax.tick_params(which="both", direction="in", top=True, right=True, width=TICK_WIDTH)
    ax.tick_params(which="major", length=MAJOR_TICK_LEN)
    ax.tick_params(which="minor", length=MINOR_TICK_LEN)
    for spine in ax.spines.values():
        spine.set_linewidth(AXIS_LINEWIDTH)


def marker_kwargs(n_points, color):
    """Sparse clouds (one dot per frame): big opaque markers;
    dense clouds (one dot per force component): small translucent ones."""
    if n_points <= 3000:
        return dict(s=34, alpha=0.75, color=color, edgecolors="white", linewidths=0.5)
    return dict(s=6, alpha=0.35, color=color, edgecolors="none")


def draw_parity(sfig, splits, xlabel, ylabel, delta_ylabel, label):
    """splits: dicts with name, color, dft, mace, rmse_text (first = underneath)."""
    ax_top, ax_bot = sfig.subplots(
        2, 1, sharex=True, gridspec_kw={"height_ratios": [3, 1], "hspace": 0.06})

    all_vals = np.concatenate([s["dft"] for s in splits] + [s["mace"] for s in splits])
    lo, hi = all_vals.min(), all_vals.max()
    pad = 0.03 * (hi - lo)
    lims = (lo - pad, hi + pad)
    n_ref = max(len(s["dft"]) for s in splits)

    # parity panel
    ax_top.plot(lims, lims, linestyle="--", linewidth=1.2, color=REF_LINE_COLOR, zorder=0)
    for s in splits:
        ax_top.scatter(s["dft"], s["mace"], rasterized=True, **marker_kwargs(n_ref, s["color"]))
    ax_top.set_xlim(lims)
    ax_top.set_ylim(lims)
    ax_top.set_aspect("equal", adjustable="datalim")   # keeps both axes the same width
    ax_top.set_ylabel(ylabel)
    ax_top.grid(alpha=0.25)
    for i, s in enumerate(splits):
        ax_top.text(0.04, 0.96 - i * 0.085, f"RMSE ({s['name']}) = {s['rmse_text']}",
                    transform=ax_top.transAxes, ha="left", va="top", fontsize=13,
                    color=s["color"],
                    bbox=dict(boxstyle="round", facecolor="white", edgecolor="0.7", alpha=0.85))
    handles = [Line2D([0], [0], marker="o", linestyle="none", markersize=8,
                      markerfacecolor=s["color"], markeredgecolor="white",
                      markeredgewidth=0.5, label=s["name"]) for s in splits]
    ax_top.legend(handles=handles, loc="lower right", handletextpad=0.4)
    # panel label: left edge of the half-figure, level with the top of the axes
    sfig.text(0.0, 1.0, label, ha="left", va="center", fontsize=24, fontweight="bold",
              family="sans-serif",
              transform=blended_transform_factory(sfig.transSubfigure, ax_top.transAxes))
    style_axes(ax_top)

    # residual panel (meV)
    max_abs = 0.0
    for s in splits:
        delta_meV = (s["mace"] - s["dft"]) * 1e3
        max_abs = max(max_abs, float(np.max(np.abs(delta_meV))))
        ax_bot.scatter(s["dft"], delta_meV, rasterized=True, **marker_kwargs(n_ref, s["color"]))
    ax_bot.axhline(0.0, linestyle="--", linewidth=1.0, color=REF_LINE_COLOR)
    ax_bot.set_ylim(-1.05 * max_abs, 1.05 * max_abs)
    ax_bot.set_xlim(lims)
    ax_bot.set_xlabel(xlabel)
    ax_bot.set_ylabel(delta_ylabel)
    ax_bot.grid(alpha=0.25)
    style_axes(ax_bot)


def main():
    d = np.load(DATA)
    splits = [("train", TRAIN_COLOR), ("validation", VALID_COLOR)]   # train underneath

    fig = plt.figure(figsize=(2 * PANEL_SIZE[0], PANEL_SIZE[1]))
    sf_a, sf_b = fig.subfigures(1, 2, wspace=0.08)

    draw_parity(
        sf_a,
        [dict(name=n, color=c, dft=d[f"{n}_energy_dft"], mace=d[f"{n}_energy_mace"],
              rmse_text=f"{1e3 * float(d[f'{n}_energy_rmse']):.2f} meV/water")
         for n, c in splits],
        "DFT energy (eV/water)", "MACE energy (eV/water)", r"$\Delta$ (meV/water)", "a")
    draw_parity(
        sf_b,
        [dict(name=n, color=c,
              dft=d[f"{n}_force_dft"].astype(float), mace=d[f"{n}_force_mace"].astype(float),
              rmse_text=rf"{1e3 * float(d[f'{n}_force_rmse']):.2f} meV/$\mathrm{{\AA}}$")
         for n, c in splits],
        r"DFT force component (eV/$\mathrm{\AA}$)", r"MACE force component (eV/$\mathrm{\AA}$)",
        r"$\Delta$ (meV/$\mathrm{\AA}$)", "b")

    for ext in ("pdf", "png"):
        out = HERE / f"FigS1.{ext}"
        fig.savefig(out, dpi=FIG_DPI)
        print(f"Saved {out}")
    plt.close(fig)


if __name__ == "__main__":
    main()
