#!/usr/bin/env python
"""Fig. S17: HSE06 electronic structure of implicitly confined a-Rh-BI.

  a) (top)    band gap E_gap vs pressure
  b) (bottom) total and O-projected DOS at 725 GPa, energies relative to E_F

Input: data/bandgap_vs_pressure.csv, data/dos_725GPa/*.dat (FHI-aims output).
Output: FigS17a.{pdf,png} and FigS17b.{pdf,png} (300 dpi).
    python make_figS17.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

PANEL_SIZE = (6.5, 5.0)     # inches
LABEL_FS = 28
FIG_DPI = 300
GAP_COLOR = "#1f4e79"
O_COLOR = "#b2182b"
DOS_XLIM = (-10, 8)         # E - E_F (eV)
DOS_YLIM = (-0.05, 5)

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


def save(fig, stem):
    fig.tight_layout()
    for ext in ("pdf", "png"):
        out = HERE / f"{stem}.{ext}"
        fig.savefig(out, dpi=FIG_DPI)
        print(f"Saved {out}")
    plt.close(fig)


def plot_gap():
    d = np.genfromtxt(DATA / "bandgap_vs_pressure.csv", delimiter=",", comments="#",
                      skip_header=2, usecols=(0, 1))
    p, gap = d[:, 0], d[:, 1]

    fig, ax = plt.subplots(figsize=PANEL_SIZE)
    ax.plot(p, gap, marker="o", markersize=8, markerfacecolor="white",
            markeredgewidth=2.0, color=GAP_COLOR)
    ax.axhline(0.0, color="black", linestyle="--", linewidth=1.2)
    ax.set_xlabel("Pressure (GPa)", fontsize=LABEL_FS)
    ax.set_ylabel(r"$E_{\mathrm{gap}}$ (eV)", fontsize=LABEL_FS)

    pad = 0.06 * (p.max() - p.min())
    ax.set_xlim(p.min() - pad, p.max() + pad)
    ax.set_ylim(bottom=min(-0.1, gap.min() - 0.2))
    # default ticks plus the lowest pressure
    ticks = sorted(set(ax.get_xticks()) | {p.min()})
    ax.set_xticks([t for t in ticks if ax.get_xlim()[0] <= t <= ax.get_xlim()[1]])
    save(fig, "FigS17a")


def load_dos(name):
    d = np.loadtxt(DATA / "dos_725GPa" / name, comments="#")
    return d[:, 0], d[:, 1]     # energy relative to E_F (eV), DOS


def plot_dos():
    fig, ax = plt.subplots(figsize=PANEL_SIZE)
    e, dos = load_dos("KS_DOS_total_tetrahedron.dat")
    ax.plot(e, dos, color="black", lw=2.8, label="Total DOS")
    e, dos = load_dos("O_l_proj_dos_tetrahedron.dat")
    ax.plot(e, dos, color=O_COLOR, lw=2.2, label="O projected")
    ax.axvline(0.0, color="black", linestyle="--", linewidth=1.2, label=r"$E_{\mathrm{F}}$")
    ax.set_xlim(*DOS_XLIM)
    ax.set_ylim(*DOS_YLIM)
    ax.set_xlabel("Energy (eV)", fontsize=LABEL_FS)
    ax.set_ylabel("DOS (a.u.)", fontsize=LABEL_FS)
    ax.legend(loc="upper right", fontsize=16)
    save(fig, "FigS17b")


if __name__ == "__main__":
    plot_gap()
    plot_dos()
