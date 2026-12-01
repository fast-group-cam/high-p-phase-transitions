#!/usr/bin/env python
"""Fig. S20: basis-set convergence of the PBE band gap of implicitly confined
a-Rh-BI (FHI-aims light / intermediate / tight species defaults).

Input: data/bandgap_vs_pressure_basis.csv.  Output: FigS20.pdf + FigS20.png (300 dpi).
    python make_figS20.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
TIERS = {"light": "#9ecae1", "intermediate": "#4292c6", "tight": "#08519c"}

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


def main():
    d = np.genfromtxt(HERE / "data" / "bandgap_vs_pressure_basis.csv", delimiter=",",
                      names=True, skip_header=2)
    p = d["pressure_GPa"]

    fig, ax = plt.subplots(figsize=(6.5, 5.0))
    for tier, color in TIERS.items():
        ax.plot(p, d[f"{tier}_eV"], marker="o", markersize=8, markerfacecolor="white",
                markeredgewidth=2.0, color=color, label=tier)
    ax.axhline(0.0, color="black", linestyle="--", linewidth=1.2)

    ax.set_xlabel("Pressure (GPa)", fontsize=28)
    ax.set_ylabel(r"$E_{\mathrm{gap}}$ (eV)", fontsize=28)
    pad = 0.06 * (p.max() - p.min())
    ax.set_xlim(p.min() - pad, p.max() + pad)
    ax.set_ylim(bottom=-0.1)
    ax.set_xticks(p)
    ax.legend(fontsize=16, loc="upper right")
    fig.tight_layout()

    for ext in ("pdf", "png"):
        out = HERE / f"FigS20.{ext}"
        fig.savefig(out, dpi=300)
        print(f"Saved {out}")


if __name__ == "__main__":
    main()
