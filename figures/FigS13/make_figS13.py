#!/usr/bin/env python
"""Fig. S13: electronic structure of the diamond-anvil cell filled with a
bilayer of ice (T = 0 K, relaxed at 500 GPa), FHI-aims PBE.

  a) species-projected (fat) band structure along Gamma-M-K-Gamma, E - E_VBM
  b) total and species-projected DOS (tetrahedron method), E - E_F

Input: data/bands_gamma_M_K_gamma.npz, data/dos/*.dat.
Output: FigS13a.{pdf,png} and FigS13b.{pdf,png} (300 dpi).
    python make_figS13.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

SPECIES = ["C", "F", "H", "O"]
COLORS = {"C": "#4d4d4d", "F": "#1f77b4", "H": "#d62728", "O": "#2ca02c"}
DOS_COLORS = {"C": "0.35", "F": "tab:blue", "H": "tab:red", "O": "tab:green"}
TICK_LABELS = {"G": r"$\Gamma$"}
BAND_RANGE = (-5.0, 5.0)    # E - E_VBM (eV)
DOS_RANGE = (-5, 10)        # E - E_F (eV)
MIN_WEIGHT = 0.02           # smallest species weight drawn as a marker
MARKER_AREA = 40            # marker area (pt^2) for weight 1


def save(fig, stem):
    for ext in ("pdf", "png"):
        out = HERE / f"{stem}.{ext}"
        fig.savefig(out, dpi=300, bbox_inches="tight")
        print(f"Saved {out}")
    plt.close(fig)


# ---------------------------------------------------------------- a) fat bands
def plot_bands():
    z = np.load(DATA / "bands_gamma_M_K_gamma.npz")
    nseg = sum(k.startswith("x_") for k in z.files)
    xs = [z[f"x_{i}"] for i in range(nseg)]
    es = [z[f"energy_{i}"] for i in range(nseg)]          # (k, state), eV
    occs = [z[f"occupation_{i}"] for i in range(nseg)]
    ws = [z[f"weight_{i}"] for i in range(nseg)]           # (species, k, state)
    ticks = z["tick_positions"]
    labels = [TICK_LABELS.get(t, t) for t in z["tick_labels"]]

    occ_all, e_all = np.concatenate(occs), np.concatenate(es)
    vbm = e_all[occ_all > 1.0].max()
    cbm = e_all[occ_all < 1.0].min()
    print(f"VBM = {vbm:.4f} eV, CBM = {cbm:.4f} eV, gap along the path = {cbm - vbm:.3f} eV")

    emin, emax = BAND_RANGE
    with plt.rc_context({"font.size": 11, "axes.linewidth": 1.1}):
        fig, axes = plt.subplots(1, len(SPECIES), figsize=(12, 4.6), sharey=True,
                                 gridspec_kw={"wspace": 0.06})
        for si, (ax, s) in enumerate(zip(axes, SPECIES)):
            for x, e, w in zip(xs, es, ws):
                E = e - vbm
                ax.plot(x, E, color="0.8", lw=0.6, zorder=1)
                W = np.nan_to_num(w[si])
                X = np.broadcast_to(x[:, None], E.shape)
                m = (E > emin) & (E < emax) & (W > MIN_WEIGHT)
                ax.scatter(X[m], E[m], s=MARKER_AREA * W[m], color=COLORS[s], alpha=0.6,
                           lw=0, zorder=2)
            for t in ticks[1:-1]:
                ax.axvline(t, color="0.6", lw=0.8)
            ax.axhline(0.0, color="0.55", lw=0.9, ls="--")
            ax.set_xticks(ticks)
            ax.set_xticklabels(labels)
            ax.set_xlim(ticks[0], ticks[-1])
            ax.set_ylim(emin, emax)
            ax.set_title(s, color=COLORS[s], fontweight="bold")
        axes[0].set_ylabel(r"$E - E_{\mathrm{VBM}}$ (eV)")
        save(fig, "FigS13a")


# ---------------------------------------------------------------------- b) DOS
def read_dos(name):
    """Energy (eV, relative to E_F) and total DOS from an FHI-aims DOS file."""
    a = np.loadtxt(DATA / "dos" / name, comments="#")
    return a[:, 0], a[:, 1]


def plot_dos():
    emin, emax = DOS_RANGE
    with plt.rc_context({"font.size": 11, "axes.linewidth": 1.1, "legend.frameon": False}):
        fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.2), sharey=True)
        e, d = read_dos("KS_DOS_total_tetrahedron.dat")
        m = (e >= emin) & (e <= emax)
        axes[0].plot(d[m], e[m], color="black", lw=1.7)
        for s in SPECIES:
            e, d = read_dos(f"{s}_l_proj_dos_tetrahedron.dat")
            m = (e >= emin) & (e <= emax)
            axes[1].plot(d[m], e[m], label=s, color=DOS_COLORS[s], lw=1.5)
        for ax, title in zip(axes, ["Total DOS", "Species projected DOS"]):
            ax.axhline(0.0, color="0.55", lw=0.9, ls="--")
            ax.set_title(title)
            ax.set_xlabel("DOS")
            ax.set_ylim(emin, emax)
            ax.set_xlim(-0.05, 20)
            ax.minorticks_on()
        axes[0].set_ylabel(r"$E - E_F$ (eV)")
        axes[1].legend()
        fig.tight_layout()
        save(fig, "FigS13b")


if __name__ == "__main__":
    plot_bands()
    plot_dos()
