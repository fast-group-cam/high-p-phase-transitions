#!/usr/bin/env python
"""Fig. S19: band structure, band-edge splitting and Wannier functions of
implicitly confined a-Rh-BI (PBE).

  a  VBM-1/VBM and CBM/CBM+1 at Gamma vs lateral pressure, relative to mu
  b  500 GPa: total + O-projected DOS | band structure Y-Gamma-S; the Gamma
     valence/conduction bands are circled and linked to c
  c  MLWFs within +-2.5 eV of E_F, two side views (VMD images in images/)

Input: data/band_edges_gamma.csv, data/dos_500GPa.csv, data/bands_500GPa.npz,
       images/wannier_view{1,2}.png.
Output: FigS19.pdf + FigS19.png (1200 dpi).
    python make_figS19.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb
from matplotlib.font_manager import FontProperties
from matplotlib.patches import ConnectionPatch, Ellipse

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
WANNIER_IMGS = [HERE / "images" / "wannier_view1.png", HERE / "images" / "wannier_view2.png"]
OUT = HERE / "FigS19"
OUT_DPI = 1200

# ---- layout (cm) ----
CM = 1.0 / 2.54
FIG_W_CM, FIG_H_CM = 18.0, 6.9
PANEL_BOTTOM_CM = 1.0
PANEL_H_CM = 5.3                # all panels share this height
LEFT_CM = 1.10                  # room for the E - mu label of a
EDGES_W_CM = 5.0
EDGES_TO_DOS_CM = 1.20          # room for the E - mu label of b
DOS_W_CM = 2.10
DOS_TO_BAND_CM = 0.12
WANNIER_IMG_GAP_CM = 0.10
BAND_TO_WANNIER_CM = 0.35
RIGHT_CM = 0.05

# ---- colours and styles ----
BAND_COLOR = "darkcyan"
VALENCE_COLOR = "#4d176e"       # RGB 77, 23, 110
CONDUCTION_COLOR = "#78fb52"    # RGB 120, 251, 82
STATIC_BAND_LINEWIDTH = 1.8
STATIC_BAND_ALPHA = 0.95
HIGHLIGHT_ABOVE_BANDS = [20, 21]        # band indices (columns of eps) shaded green at Gamma
HIGHLIGHT_BELOW_BANDS = [16, 17, 18, 19]  # ... and purple
HIGHLIGHT_DELTA_FRAC = 0.42             # half-width of the shading, fraction of Y-Gamma-S
HIGHLIGHT_LINEWIDTH = 2.1
DOS_STYLE = {
    "total": dict(label="DOS", color="#111111", linestyle="-", linewidth=1.75, alpha=0.70),
    "O": dict(label="O DOS", color=BAND_COLOR, linestyle=(0, (2.0, 0.75)), linewidth=1.65,
              alpha=1.0),
}
SHADE_VALENCE_ALPHA = 0.25
DOS_XPAD_FRACTION = 0.035
FERMI_LINE_STYLE = dict(color="black", lw=0.8, ls="--")
E_RANGE = (-4.0, 4.0)           # E - mu (eV), panel b
K_LABELS = {"G": r"$\Gamma$"}
PATH = (3, 5)                   # indices of Y and S in the k-path boundaries

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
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
    "lines.linewidth": 1.8,
    "lines.markersize": 4.0,
    "legend.frameon": False,
})


def _font(size: float, bold: bool) -> FontProperties:
    """Arial if installed, otherwise matplotlib's default sans-serif."""
    weight = "bold" if bold else "normal"
    try:
        path = font_manager.findfont(
            FontProperties(family="Arial", weight=weight), fallback_to_default=False
        )
        return FontProperties(fname=path, size=size)
    except ValueError:
        return FontProperties(family="DejaVu Sans", weight=weight, size=size)


PANEL_LABEL_FONT = _font(10.0, bold=True)


# ============================================================ layout
def make_axes(fig):
    def cm_box(x0, y0, w, h):
        return [x0 / FIG_W_CM, y0 / FIG_H_CM, w / FIG_W_CM, h / FIG_H_CM]

    y0, h = PANEL_BOTTOM_CM, PANEL_H_CM
    # c: the two Wannier images stacked at equal width, flush right
    inv_aspects = [mpimg.imread(p).shape[0] / mpimg.imread(p).shape[1] for p in WANNIER_IMGS]
    w_c = (h - WANNIER_IMG_GAP_CM) / sum(inv_aspects)
    h_top, h_bot = (w_c * r for r in inv_aspects)
    x_c = FIG_W_CM - RIGHT_CM - w_c

    x = LEFT_CM
    ax_edges = fig.add_axes(cm_box(x, y0, EDGES_W_CM, h))
    x += EDGES_W_CM + EDGES_TO_DOS_CM
    ax_dos = fig.add_axes(cm_box(x, y0, DOS_W_CM, h))
    x += DOS_W_CM + DOS_TO_BAND_CM
    w_band = x_c - BAND_TO_WANNIER_CM - x
    ax_band = fig.add_axes(cm_box(x, y0, w_band, h), sharey=ax_dos)
    ax_w_top = fig.add_axes(cm_box(x_c, y0 + h - h_top, w_c, h_top))
    ax_w_bot = fig.add_axes(cm_box(x_c, y0, w_c, h_bot))
    return ax_edges, ax_dos, ax_band, [ax_w_top, ax_w_bot]


# ============================================================ a) band edges
def plot_edge_states(ax):
    d = np.genfromtxt(DATA / "band_edges_gamma.csv", delimiter=",", names=True, skip_header=1)
    p, mu = d["pressure_GPa"], d["mu_eV"]
    vbm_m1, vbm = d["vbm_minus1_eV"] - mu, d["vbm_eV"] - mu
    cbm, cbm_p1 = d["cbm_eV"] - mu, d["cbm_plus1_eV"] - mu
    vc, cc = VALENCE_COLOR, CONDUCTION_COLOR

    ax.fill_between(p, vbm_m1, vbm, color=vc, alpha=0.18, linewidth=0, zorder=1)
    ax.plot(p, vbm, "o-", color=vc, markerfacecolor="white", markeredgewidth=0.9,
            linewidth=1.55, label="VBM", zorder=4)
    ax.plot(p, vbm_m1, "o--", color=vc, markerfacecolor="white", markeredgewidth=0.9,
            linewidth=1.35, alpha=0.82, label="VBM$-$1", zorder=4)
    ax.fill_between(p, cbm, cbm_p1, color=cc, alpha=0.18, linewidth=0, zorder=1)
    ax.plot(p, cbm, "s-", color=cc, markerfacecolor="white", markeredgewidth=0.9,
            linewidth=1.55, label="CBM", zorder=4)
    ax.plot(p, cbm_p1, "s--", color=cc, markerfacecolor="white", markeredgewidth=0.9,
            linewidth=1.35, alpha=0.82, label="CBM+1", zorder=4)

    ax.axhline(0.0, **FERMI_LINE_STYLE, zorder=0)
    ax.set_xlabel(r"Lateral pressure $P_\parallel$ (GPa)")
    ax.set_ylabel(r"$E-\mu$ (eV)")
    ax.set_xticks(p)
    ax.set_xticklabels([f"{x:g}" for x in p])
    ax.legend(loc="lower right", ncol=2, fontsize=6.0, handlelength=1.6, handletextpad=0.4,
              columnspacing=0.7, labelspacing=0.25, borderaxespad=0.30)
    ax.minorticks_on()


# ============================================================ b) DOS
def plot_dos(ax):
    d = np.genfromtxt(DATA / "dos_500GPa.csv", delimiter=",", names=True, skip_header=1)
    E = d["E_minus_mu_eV"]
    handles = []
    for key, col in (("total", "dos_total"), ("O", "dos_O")):
        dos, style = d[col], DOS_STYLE[key]
        if key == "O":   # shade the occupied O states
            ax.fill_betweenx(E, 0.0, dos, where=E <= 0.0, interpolate=True, color=style["color"],
                             alpha=SHADE_VALENCE_ALPHA, linewidth=0, zorder=1)
        h, = ax.plot(dos, E, color=style["color"], linestyle=style["linestyle"],
                     linewidth=style["linewidth"], alpha=style["alpha"], label=style["label"],
                     zorder=4 if key == "total" else 3)
        handles.append(h)

    ax.axhline(0.0, **FERMI_LINE_STYLE, zorder=2)
    ax.set_ylim(*E_RANGE)
    xmax = 1.05 * max(d["dos_total"].max(), d["dos_O"].max())
    ax.set_xlim(-DOS_XPAD_FRACTION * xmax, xmax)
    ax.set_xlabel("DOS (a.u.)")
    ax.tick_params(axis="x", labelbottom=False)
    ax.set_ylabel(r"$E-\mu$ (eV)")
    ax.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.97, 0.67), fontsize=6.0,
              handlelength=1.25, handletextpad=0.45, labelspacing=0.20, borderaxespad=0.25)
    ax.minorticks_on()


# ============================================================ b) bands
def gradient_segment(ax, x, y, x0, delta, colour):
    """Band line coloured from BAND_COLOR (|x - x0| = delta) to `colour` (x = x0)."""
    mask = (x >= x0 - delta) & (x <= x0 + delta)
    if np.count_nonzero(mask) < 2:
        return
    xs, ys = x[mask], y[mask]
    pts = np.column_stack([xs, ys]).reshape(-1, 1, 2)
    segs = np.concatenate([pts[:-1], pts[1:]], axis=1)
    t = np.clip(1.0 - np.abs(0.5 * (xs[:-1] + xs[1:]) - x0) / delta, 0.0, 1.0)
    c0, c1 = np.array(to_rgb(BAND_COLOR)), np.array(to_rgb(colour))
    cols = [tuple((1.0 - ti) * c0 + ti * c1) for ti in t]
    ax.add_collection(LineCollection(segs, colors=cols, linewidths=HIGHLIGHT_LINEWIDTH,
                                     capstyle="round", joinstyle="round", zorder=20))


def plot_band(ax):
    z = np.load(DATA / "bands_500GPa.npz")
    x, eps, bnd = z["x"], z["eps"], [float(v) for v in z["boundaries"]]
    i0, i1 = PATH
    # equal widths for Y-Gamma and Gamma-S
    b0, b1, b2 = bnd[i0], bnd[i0 + 1], bnd[i1]
    left = x <= b1
    x = np.where(left, (x - b0) / (b1 - b0), 1.0 + (x - b1) / (b2 - b1))
    bnd[i0], bnd[i0 + 1], bnd[i1] = 0.0, 1.0, 2.0

    for ib in range(eps.shape[1]):
        ax.plot(x, eps[:, ib], color=BAND_COLOR, alpha=STATIC_BAND_ALPHA,
                linewidth=STATIC_BAND_LINEWIDTH)
    delta = HIGHLIGHT_DELTA_FRAC * (bnd[i1] - bnd[i0])
    for bands, colour in ((HIGHLIGHT_ABOVE_BANDS, CONDUCTION_COLOR),
                          (HIGHLIGHT_BELOW_BANDS, VALENCE_COLOR)):
        for ib in bands:
            gradient_segment(ax, x, eps[:, ib], bnd[4], delta, colour)

    shown = bnd[i0:i1 + 1]
    for xb in shown[1:-1]:
        ax.axvline(xb, color="0.7", lw=0.65)
    ax.set_xlim(shown[0], shown[-1])
    ax.set_xticks(shown)
    ax.set_xticklabels([K_LABELS.get(k, k) for k in z["k_labels"][i0:i1 + 1]])
    ax.axhline(0.0, **FERMI_LINE_STYLE)
    ax.set_ylim(*E_RANGE)
    ax.tick_params(axis="y", labelleft=False)
    ax.minorticks_on()
    ax.tick_params(axis="x", which="minor", bottom=False, top=False)


def connect_band_to_wannier(ax_band, ax_wannier):
    """Ellipses around the Gamma bands, linked to the Wannier image."""
    callouts = [
        dict(center=(1.1, 1.25), color=CONDUCTION_COLOR, target=(0.57, 0.86), rad=0.08),
        dict(center=(1.1, -1.25), color=VALENCE_COLOR, target=(0.49, 0.36), rad=-0.06),
    ]
    for s in callouts:
        ax_band.add_patch(Ellipse(s["center"], 1.4, 2.45, fill=False, edgecolor=s["color"],
                                  linewidth=1.35, zorder=25))
        ax_band.figure.add_artist(ConnectionPatch(
            xyA=s["center"], coordsA=ax_band.transData, xyB=s["target"],
            coordsB=ax_wannier.transAxes, arrowstyle="-",
            connectionstyle=f"arc3,rad={s['rad']}", linestyle=(0, (2.2, 2.2)),
            linewidth=0.95, color=s["color"], alpha=0.92, zorder=24))


# ============================================================ c) Wannier images
def plot_wannier_images(axs):
    images = []
    for ax, path in zip(axs, WANNIER_IMGS):
        images.append(ax.imshow(mpimg.imread(path), interpolation="lanczos"))
        ax.set_anchor("C")
        ax.set_axis_off()
    return images


# ============================================================ assembly
def add_title_over(fig, axs, text):
    x0 = min(a.get_position().x0 for a in axs)
    x1 = max(a.get_position().x1 for a in axs)
    y1 = max(a.get_position().y1 for a in axs)
    fig.text(0.5 * (x0 + x1), y1 + 0.012, text, ha="center", va="bottom", fontsize=7.0)


def main():
    # 18 x 6.9 cm, rounded down to 1/100 inch (7.08 x 2.71 in) as in the SI version
    fig = plt.figure(figsize=(int(FIG_W_CM * CM * 100) / 100, int(FIG_H_CM * CM * 100) / 100))
    ax_edges, ax_dos, ax_band, ax_wanniers = make_axes(fig)

    plot_edge_states(ax_edges)
    plot_dos(ax_dos)
    plot_band(ax_band)
    images = plot_wannier_images(ax_wanniers)
    connect_band_to_wannier(ax_band, ax_wanniers[0])

    add_title_over(fig, [ax_edges], r"a-Rh-BI (implicit), $\Gamma$ point")
    add_title_over(fig, [ax_dos, ax_band], "a-Rh-BI (implicit), 500 GPa")
    for label, ax in (("a", ax_edges), ("b", ax_dos), ("c", ax_wanniers[0])):
        bbox = ax.get_position()
        fig.text(bbox.x0, bbox.y1 + 0.012, label, ha="left", va="bottom",
                 fontproperties=PANEL_LABEL_FONT, color="#111111")
    for ax in (ax_edges, ax_dos, ax_band):
        for spine in ax.spines.values():
            spine.set_linewidth(0.85)

    fig.savefig(OUT.with_suffix(".png"), dpi=OUT_DPI)
    print(f"Saved {OUT.with_suffix('.png')}")
    # PDF: embed the Wannier images at their native resolution (no resampling)
    for im in images:
        im.set_interpolation("none")
    fig.savefig(OUT.with_suffix(".pdf"))
    print(f"Saved {OUT.with_suffix('.pdf')}")


if __name__ == "__main__":
    main()
