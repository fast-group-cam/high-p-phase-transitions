#!/usr/bin/env python
"""Fig. S7: vibrational DOS (total, H- and O-projected) and zero-point energy
of the high-pressure candidates at T = 0 K and 500 GPa (MACE phonons).
Left: a-Ch-BI.  Right: a-Rh-BI.

The ZPE label is taken from data/vdos_meta.json and checked against the
first moment of the plotted VDOS, ZPE = 1/2 * integral(hbar*w g(w) dw) / n_H2O.

Input: data/.  Output: FigS7.pdf + FigS7.png (300 dpi).
    python make_figS7.py
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
PHASES = ["a-Ch-BI", "a-Rh-BI"]          # left, right panel
PANEL_SIZE = (5.1, 3.8)                  # inches per panel
FIG_DPI = 300

plt.rcParams.update({
    "font.size": 12,
    "axes.labelsize": 12,
    "xtick.labelsize": 12,
    "legend.fontsize": 12,
    "axes.linewidth": 1.0,
    "xtick.direction": "in",
    "xtick.top": True,
    "legend.frameon": False,
    "mathtext.default": "regular",
})


def load(phase):
    """Energy (cm^-1, eV) and total / H / O VDOS (states per cm^-1 per cell)."""
    a = np.loadtxt(DATA / f"vdos_{phase}_500GPa.csv", delimiter=",", skiprows=1)
    return a.T


def zpe_from_vdos(x, e_eV, total):
    n_water = np.trapezoid(total, x) / 9.0       # 3N modes per cell, 3 atoms per H2O
    return 0.5 * np.trapezoid(e_eV * total, x) / n_water


def draw(ax, phase, zpe):
    x, e_eV, total, h, o = load(phase)
    check = zpe_from_vdos(x, e_eV, total)
    assert abs(check - zpe) < 2e-3, f"{phase}: ZPE {zpe} vs VDOS integral {check:.4f}"

    ax.fill_between(x, 0, total, color="0.5", alpha=0.1, lw=0)
    ax.plot(x, total, color="black", lw=1.8, label="total")
    ax.plot(x, h, color="tab:blue", lw=1.4, label="H")
    ax.plot(x, o, color="tab:red", lw=1.2, label="O")
    ax.set_xlim(0, x[-1])
    ax.set_ylim(0, 1.25 * total.max())
    ax.set_yticks([])
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.set_xlabel(r"phonon energy ħω (cm$^{-1}$)")
    ax.set_ylabel("VDOS (arb. units)")
    ax.legend(loc="upper right", handlelength=2.0)
    ax.text(0.74, 0.84, f"ZPE = {zpe:.3f} eV / H$_2$O", transform=ax.transAxes,
            ha="right", va="center", fontsize=11)


def main():
    meta = json.loads((DATA / "vdos_meta.json").read_text())
    fig, axes = plt.subplots(1, 2, figsize=(2 * PANEL_SIZE[0], PANEL_SIZE[1]))
    for ax, phase in zip(axes, PHASES):
        draw(ax, phase, meta[phase]["zpe_eV_per_H2O"])
    fig.tight_layout(w_pad=2.0)
    for ext in ("pdf", "png"):
        out = HERE / f"FigS7.{ext}"
        fig.savefig(out, dpi=FIG_DPI, bbox_inches="tight")
        print(f"Saved {out}")


if __name__ == "__main__":
    main()
