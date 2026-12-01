#!/usr/bin/env python
"""Fig. S16: volume per H2O under explicit diamond-anvil confinement at
300-1250 K, with the BLYP P-V equation of state of bulk ice X for comparison.

The height of the water slit lies between h_H (between the outward-pointing
H sheets) and h_F (between the F termination planes). The curve uses the
midpoint height (h_F + h_H)/2. The band spans h_H + (h_F - h_H)/4 to
h_F - (h_F - h_H)/4. At fixed lateral area and number of molecules the volume
is linear in h, so the band edges are interpolated between V_F and V_H.

Input: data/slit_density_explicit_<T>K.txt (densities for h_F, h_mid, h_H),
       data/V_ice_X_BLYP.csv.
Output: FigS16.pdf + FigS16.png (1200 dpi).
    python make_figS16.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
TEMPERATURES_K = [300, 750, 1000, 1250]
MAX_PRESSURE_GPA = 600            # highest pressure run at all four temperatures
EXTREME_TRIM = 0.25               # fraction of the h_F <-> h_H range cut off each side of the band
BAND_ALPHA = 0.20
REFERENCE_LABEL = "Ice X, BLYP\nDOI: 10.1038/s41563-026-02732-1"

M_H2O_G_PER_MOL = 18.01528
N_AVOGADRO = 6.02214076e23
RHO_FACTOR = M_H2O_G_PER_MOL / N_AVOGADRO * 1e24   # rho (g/cm^3) = RHO_FACTOR / V (A^3)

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


def to_volume(rho, rho_err):
    """V = RHO_FACTOR / rho (A^3 per H2O); the relative error is unchanged."""
    V = RHO_FACTOR / rho
    return V, V * rho_err / rho


def load(T):
    """Columns: P, T, h_F, err, h_mid, err, h_H, err, rho_F, err, rho_mid, err, rho_H, err, ..."""
    d = np.loadtxt(DATA / f"slit_density_explicit_{T}K.txt", ndmin=2)
    d = d[d[:, 0] <= MAX_PRESSURE_GPA]
    d = d[np.argsort(d[:, 0])]
    V_F, _ = to_volume(d[:, 8], d[:, 9])
    V_mid, V_mid_err = to_volume(d[:, 10], d[:, 11])
    V_H, _ = to_volume(d[:, 12], d[:, 13])
    return dict(P=d[:, 0], V_mid=V_mid, V_mid_err=V_mid_err,
                band_hi=V_F + EXTREME_TRIM * (V_H - V_F),
                band_lo=V_F + (1.0 - EXTREME_TRIM) * (V_H - V_F))


def main():
    fig, ax = new_figure()
    ref = np.loadtxt(DATA / "V_ice_X_BLYP.csv", delimiter=",", skiprows=1)
    ref = ref[np.argsort(ref[:, 0])]
    ax.plot(ref[:, 0], ref[:, 1], color="black", ls=(0, (4, 2)), lw=1.2, zorder=8,
            label=REFERENCE_LABEL)

    for T in TEMPERATURES_K:
        d, c = load(T), COLORS[T]
        ax.fill_between(d["P"], d["band_lo"], d["band_hi"], color=c, alpha=BAND_ALPHA,
                        lw=0, zorder=2)
        ax.errorbar(d["P"], d["V_mid"], yerr=d["V_mid_err"], fmt="o-", lw=LINEWIDTH,
                    ms=MARKERSIZE, capsize=CAPSIZE, color=c, mfc=c, mec="black",
                    mew=0.35, zorder=6, label=f"{T} K")

    ax.set_xlabel("Pressure (GPa)")
    ax.set_ylabel(r"Volume per H$_2$O (Å$^3$)")
    ax.legend(loc="upper right", handlelength=1.5, labelspacing=0.18, borderaxespad=0.4)
    style_axes(ax)

    for ext in ("pdf", "png"):
        out = HERE / f"FigS16.{ext}"
        fig.savefig(out, dpi=1200)
        print(f"Saved {out}")


if __name__ == "__main__":
    main()
