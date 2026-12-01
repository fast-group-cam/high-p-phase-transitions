#!/usr/bin/env python
"""Fig. S2: relative enthalpy of the low-pressure monolayer phases
(0-25 GPa, T = 0 K, w = 5 A), relative to flat-rhombic (f-Rh) ice.

Input: data/<phase>.csv.  Output: FigS2.pdf + FigS2.png (300 dpi).
    python make_figS2.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent

# (file in data/, legend label, style); drawn in this order
PHASES = [
    ("hexagonal", "hexagonal",          dict(color="black",     marker="o")),
    ("CT",        "Cairo-tiling (CT)",  dict(color="red",       marker="s")),
    ("f-Sq",      "flat square (f-Sq)", dict(color="royalblue", marker="^")),
    ("f-Rh",      "flat rhombic (f-Rh)", dict(color="purple",   marker="D")),
]
REFERENCE = "f-Rh"
DEGENERACY_MEV = 5.0      # shaded +-5 meV/H2O window

plt.rcParams.update({
    "font.size": 12,
    "axes.labelsize": 13,
    "legend.fontsize": 10,
    "xtick.labelsize": 11,
    "ytick.labelsize": 11,
    "axes.linewidth": 1.0,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.major.size": 5,
    "ytick.major.size": 5,
    "lines.linewidth": 1.8,
    "lines.markersize": 7,
    "legend.frameon": False,
})


def load(name):
    """Pressure (GPa) and enthalpy per H2O (eV) from a scan summary, sorted by P."""
    d = np.genfromtxt(HERE / "data" / f"{name}.csv", delimiter=",", names=True)
    order = np.argsort(d["pressure_raw_GPa"])
    return d["pressure_raw_GPa"][order], d["enthalpy_per_H2O_eV"][order]


def main():
    p_ref, h_ref = load(REFERENCE)
    fig, ax = plt.subplots(figsize=(5.2, 3.9))

    for name, label, style in PHASES:
        p, h = load(name)
        common, i, j = np.intersect1d(p, p_ref, return_indices=True)
        ax.plot(common, 1e3 * (h[i] - h_ref[j]), label=label, markerfacecolor="none",
                markeredgewidth=1.2, **style)

    ax.axhline(0.0, color="black", linestyle="--", linewidth=1.0)
    for y in (DEGENERACY_MEV, -DEGENERACY_MEV):
        ax.axhline(y, color="gray", linestyle=":", linewidth=1.0)
    ax.fill_between(ax.get_xlim(), -DEGENERACY_MEV, DEGENERACY_MEV,
                    color="gray", alpha=0.10, zorder=0)

    ax.set_xlabel("Pressure (GPa)")
    ax.set_ylabel(r"$\Delta H$ (meV/H$_2$O)")
    ax.legend(loc="best", ncol=1, handlelength=2.2, columnspacing=1.2)
    fig.tight_layout()

    for ext in ("pdf", "png"):
        out = HERE / f"FigS2.{ext}"
        fig.savefig(out, dpi=300, bbox_inches="tight")
        print(f"Saved {out}")


if __name__ == "__main__":
    main()
