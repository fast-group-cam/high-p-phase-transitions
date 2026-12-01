#!/usr/bin/env python3
"""
Figure 3: water confined between F-terminated diamond (111) anvils.

    a   side view of the diamond anvil cell + top view of the O lattice of the
        water bilayer (renders/side.png, renders/top.png from render_all.sh)
    b   F(delta) - F_min at 1250 K   (data/fe_profiles_1250K.npz, O-H...O H only)
    c   F(phi)   - F_min at 1250 K   (same; y shared with b)
    d   conductivity sigma vs P      (data/cond_coord_<T>K.txt)
    e   O-H coordination C_OH vs P   (same)

At 750 K the points in data/cond_coord_750K-init1250K.txt (runs started from
1250 K) replace the cold-start points at the same pressure.

Outputs: Fig3.pdf, Fig3.png
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.colors as mcolors
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, MultipleLocator

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
FE_DATA = DATA / "fe_profiles_1250K.npz"
SIDE_IMAGE = HERE / "renders" / "side.png"   # anvils cut to 3 C bilayers, O layers in 2 shades
TOP_IMAGE = HERE / "renders" / "top.png"     # O only, in-layer O-O lattice lines
OUT = HERE / "Fig3"


# ============================================================
# FIGURE KNOBS
# ============================================================

CM = 1.0 / 2.54
FIG_W_CM = 18.0
FIG_H_CM = 10.0

TEMPS = (300, 750, 1000, 1250)
P_MAX = 600.0                  # GPa, higher pressures are dropped
X_LIMITS = (25.0, 625.0)
HOT_START = {750: "750K-init1250K"}   # T -> runs that replace the cold-start points

# free-energy curves (b, c): pressure -> shade of the 1250 K colour
# (> 0 towards white, < 0 towards black)
FE_TEMPERATURE = 1250
FE_CURVES = {50: 0.70, 100: 0.40, 200: 0.0, 500: -0.5}
FE_SPLIT = "_OH"               # "" = all H, "_OH" = O-H...O, "_FH" = O-H...F
DELTA_XLIM = (-1.0, 1.0)
FE_YLIM = (0.0, 0.15)
LEGEND_FE_ANCHOR = (0.50, 0.97)

# panel a: side view (top) + top view (bottom) at the same Angstrom/cm scale
RENDER_CAPTION = "F-terminated diamond (111)"
A_W_CM = 4.75                  # width of panel a
A_X0_CM = 0.30                 # left margin for the letter "a"
A_O_COLORS = {"upper O layer": (0.84, 0.10, 0.10),   # = O2_RGB / O1_RGB in render_all.sh
              "lower O layer": (0.96, 0.60, 0.56)}

# MD curves in d/e (as in Fig. 2)
MD_LW, MD_MS, MD_MEW, MD_CAPSIZE = 1.6, 3.2, 0.3, 1.2
FE_LW = MD_LW
SIGMA_YLIM = (1e-3, 1.3e2)
SUPERIONIC_SIGMA = 1.0         # S/cm; grey above (as in Fig. 2)
SHADE_COLOR = "#d6d6d6"
SUPERIONIC_TEXT_XY = (0.5, 0.885)

# sketch in the empty top-left of e: O-H...O  --P-->  O-H-O
BOND_SKETCH_BOX = (0.05, 0.62, 0.50, 0.32)   # axes fraction (x0, y0, w, h)
O_COLOR, H_COLOR = "#d01c1c", "white"

# layout (cm)
PANELS_TOP_CM = 0.30
PANELS_BOTTOM_CM = 1.00
RIGHT_MARGIN_CM = 0.27
RENDER_GAP_CM = 1.35           # panel a right edge -> b/d left spine
COL_GAP_CM = 1.30              # b right spine -> c left spine
ROW_GAP_CM = 1.20              # b bottom spine -> d top spine

INK = "#111111"
TEMP_COLORS = {300: "#22306b", 750: "#6c3a9e", 1000: "#c23f7a", 1250: "#f0693a"}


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
SUPERIONIC_FONT = _font(8.0, bold=True)


# ============================================================
# DATA
# ============================================================

def read_summary(name):
    """Columns: P, T, C_OH, C_OH err, sigma, sigma err, ... (see file header)."""
    return np.loadtxt(DATA / f"cond_coord_{name}.txt", comments="#", ndmin=2)


def load_summary(T):
    """P, C_OH, C_OH err, sigma, sigma err (hot-start points swapped in)."""
    d = read_summary(f"{T}K")
    if T in HOT_START:
        hot = read_summary(HOT_START[T])
        d = np.vstack([d[~np.isin(d[:, 0], hot[:, 0])], hot])
    d = d[d[:, 0] <= P_MAX]
    d = d[np.argsort(d[:, 0])]
    return d[:, 0], d[:, 2], d[:, 3], d[:, 4], d[:, 5]


def load_fe_profiles(split=FE_SPLIT):
    """out[coord][P] = (x, F - min F, F err); each curve is shifted to its own minimum."""
    d = np.load(FE_DATA)
    out = {"delta": {}, "phi": {}}
    for i, P in enumerate(int(p) for p in d["pressures_GPa"]):
        y = d[f"F_delta{split}_eV"][i]
        out["delta"][P] = (d["delta_centers_A"], y - np.nanmin(y),
                           d[f"F_delta{split}_err_eV"][i])
        # periodic in phi: close the curve at +-180 deg
        x, y, e = d["phi_centers_deg"], d[f"F_phi{split}_eV"][i], d[f"F_phi{split}_err_eV"][i]
        y = y - np.nanmin(y)
        y_edge, e_edge = 0.5 * (y[0] + y[-1]), 0.5 * (e[0] + e[-1])
        out["phi"][P] = (np.r_[-180.0, x, 180.0], np.r_[y_edge, y, y_edge],
                         np.r_[e_edge, e, e_edge])
    return out


def load_trimmed(path):
    img = mpimg.imread(path)[..., :3]
    content = np.linalg.norm(img - 1.0, axis=2) > 0.035
    ys = np.where(content.any(axis=1))[0]
    xs = np.where(content.any(axis=0))[0]
    return img[ys.min():ys.max() + 1, xs.min():xs.max() + 1]


# ============================================================
# HELPERS
# ============================================================

def style_axes(ax):
    ax.tick_params(which="both", direction="in", top=True, right=True, width=0.85)
    ax.minorticks_on()
    ax.tick_params(which="minor", length=1.6, width=0.6)


def shade(color, amount):
    """Mix towards white (amount > 0) or black (amount < 0)."""
    rgb = np.array(mcolors.to_rgb(color))
    target = 1.0 if amount > 0 else 0.0
    return rgb + abs(amount) * (target - rgb)


def add_column_labels(fig, axes, labels):
    """Panel letters at the top-left of each axes, aligned with the outermost y-label."""
    renderer = fig.canvas.get_renderer()
    to_fig = fig.transFigure.inverted()
    x = min(to_fig.transform(ax.get_tightbbox(renderer).p0)[0] for ax in axes)
    for ax, label in zip(axes, labels):
        fig.text(x, ax.get_position().y1, label, ha="left", va="top",
                 fontproperties=PANEL_LABEL_FONT)


# ============================================================
# PANELS
# ============================================================

def draw_render(ax, img):
    im = ax.imshow(img, interpolation="lanczos")
    ax.axis("off")
    return im


def add_layer_key(fig, ax_render, ax_ref):
    """'upper / lower O layer' key under panel a, on the baseline of ax_ref's x-label."""
    renderer = fig.canvas.get_renderer()
    ax_ref.get_tightbbox(renderer)            # lays out the x-label
    label = ax_ref.xaxis.label
    _, _, descent = label._get_layout(renderer)
    y_px = label.get_window_extent(renderer).y0 + descent
    y = fig.transFigure.inverted().transform((0.0, y_px))[1]
    box = ax_render.get_position()
    x = 0.5 * (box.x0 + box.x1)
    fs = plt.rcParams["axes.labelsize"]
    handles = [Line2D([], [], ls="none", marker="o", ms=4.5, mfc=c, mec="none", label=l)
               for l, c in A_O_COLORS.items()]
    # legend text is centred on the marker row: lift it so the baseline sits on y
    y_mid = y + 0.36 * fs / 72 / fig.get_figheight()
    fig.legend(handles=handles, loc="center", ncol=2, frameon=False, fontsize=fs,
               bbox_to_anchor=(x, y_mid), handletextpad=0.1, columnspacing=0.9,
               borderaxespad=0.0, borderpad=0.0)


def draw_fe(ax, profiles, show_legend=False):
    for P, amount in FE_CURVES.items():
        x, y, _ = profiles[P]
        ax.plot(x, y, color=shade(TEMP_COLORS[FE_TEMPERATURE], amount), lw=FE_LW,
                zorder=4, label=f"{P} GPa")
    ax.set_ylim(*FE_YLIM)
    ax.yaxis.set_major_locator(MultipleLocator(0.05))
    if show_legend:
        ax.legend(loc="upper center", bbox_to_anchor=LEGEND_FE_ANCHOR,
                  title=rf"$T$ = {FE_TEMPERATURE} K", alignment="left",
                  ncol=2, title_fontsize=plt.rcParams["legend.fontsize"],
                  handlelength=2.2, labelspacing=0.25, columnspacing=1.0,
                  borderaxespad=0.0)


def draw_delta(ax, fe):
    draw_fe(ax, fe["delta"])
    ax.set_ylabel(r"$F - F_{\mathrm{min}}$ (eV)")
    ax.set_xlim(*DELTA_XLIM)
    ax.xaxis.set_major_locator(MultipleLocator(0.5))
    ax.set_xlabel(r"$\delta$ ($\mathrm{\AA}$)")


def draw_phi(ax, fe):
    draw_fe(ax, fe["phi"], show_legend=True)
    ax.set_xlim(-180, 180)
    ax.xaxis.set_major_locator(MultipleLocator(90))
    ax.xaxis.set_minor_locator(MultipleLocator(30))
    ax.set_xlabel(r"$\phi$ (deg)")


def draw_md(ax, md, which):
    for T, (P, coh, coh_err, sig, sig_err) in md.items():
        y, ye = (sig, sig_err) if which == "sigma" else (coh, coh_err)
        ax.errorbar(P, y, yerr=ye, fmt="o-", lw=MD_LW, ms=MD_MS, capsize=MD_CAPSIZE,
                    color=TEMP_COLORS[T], mec="black", mew=MD_MEW,
                    label=f"{T} K", zorder=5)
    ax.set_xlim(*X_LIMITS)
    ax.xaxis.set_major_locator(MultipleLocator(100))
    ax.set_xlabel(r"Pressure $P$ (GPa)")


def draw_conductivity(ax, md):
    ax.set_yscale("log")
    ax.set_ylim(*SIGMA_YLIM)
    ax.yaxis.set_major_locator(FixedLocator(10.0 ** np.arange(-4, 4, 2)))
    y_lo, y_hi = ax.get_ylim()
    ax.axhspan(max(SUPERIONIC_SIGMA, y_lo), y_hi, color=SHADE_COLOR, lw=0, zorder=0)
    ax.text(*SUPERIONIC_TEXT_XY, "Superionic", transform=ax.transAxes, ha="center",
            va="center", fontproperties=SUPERIONIC_FONT, color=INK, zorder=6)
    draw_md(ax, md, "sigma")
    ax.set_ylabel(r"Conductivity $\sigma$ (S cm$^{-1}$)")


def draw_coordination(ax, md):
    draw_md(ax, md, "coh")
    ax.yaxis.set_major_locator(MultipleLocator(0.2))
    ax.set_ylabel(r"$C_{\mathrm{OH}}$")
    ax.legend(loc="lower right", ncol=1, handlelength=1.5, columnspacing=1.0,
              labelspacing=0.2, borderaxespad=0.6)
    draw_bond_sketch(ax)


def draw_bond_sketch(ax):
    """Molecular O-H...O (H-bond) turning into the symmetric O-H-O bond."""
    ins = ax.inset_axes(BOND_SKETCH_BOX)
    ins.set_xlim(-0.5, 7.4)
    ins.set_ylim(-0.95, 0.95)
    ins.set_aspect("equal", adjustable="box", anchor="NW")
    ins.axis("off")

    d_oo, r_o, r_h = 2.4, 0.34, 0.19
    small = plt.rcParams["legend.fontsize"] - 0.6

    def motif(x0, x_h, symmetric, label):
        ins.plot([x0, x_h], [0, 0], color=INK, lw=1.1, solid_capstyle="butt", zorder=1)
        ins.plot([x_h, x0 + d_oo], [0, 0], color=INK, lw=1.1 if symmetric else 0.9,
                 ls="-" if symmetric else (0, (1.2, 1.4)), zorder=1)
        for x in (x0, x0 + d_oo):
            ins.add_patch(plt.Circle((x, 0), r_o, fc=O_COLOR, ec=INK, lw=0.5, zorder=2))
        ins.add_patch(plt.Circle((x_h, 0), r_h, fc=H_COLOR, ec=INK, lw=0.5, zorder=3))
        ins.text(x0 + 0.5 * d_oo, -0.62, label, ha="center", va="top", fontsize=small)

    motif(0.0, 0.95, False, "H-bond")
    motif(4.6, 4.6 + 0.5 * d_oo, True, "symmetric")
    ins.annotate("", xy=(4.05, 0), xytext=(2.95, 0),
                 arrowprops=dict(arrowstyle="-|>", lw=0.8, color=INK,
                                 shrinkA=0, shrinkB=0, mutation_scale=6))
    ins.text(3.5, 0.22, r"$P$", ha="center", va="bottom", fontsize=small)


# ============================================================
# MAIN
# ============================================================

def main():
    for path in (SIDE_IMAGE, TOP_IMAGE):
        if not path.exists():
            raise SystemExit(f"{path.relative_to(HERE)} is missing: run ./render_all.sh first.")
    md = {T: load_summary(T) for T in TEMPS}
    fe = load_fe_profiles()
    side, top = load_trimmed(SIDE_IMAGE), load_trimmed(TOP_IMAGE)

    fig = plt.figure(figsize=(FIG_W_CM * CM, FIG_H_CM * CM), facecolor="white")

    def cm_box(x0, y0, w, h):
        return [x0 / FIG_W_CM, y0 / FIG_H_CM, w / FIG_W_CM, h / FIG_H_CM]

    # a: side view at the top, top view at the bottom; both renders have the
    # same Angstrom/px, so they get the same cm/px here
    h_cm = FIG_H_CM - PANELS_TOP_CM - PANELS_BOTTOM_CM
    render_w_cm = A_X0_CM + A_W_CM
    cm_px = A_W_CM / max(side.shape[1], top.shape[1])
    sw, sh = side.shape[1] * cm_px, side.shape[0] * cm_px
    tw, th = top.shape[1] * cm_px, top.shape[0] * cm_px
    x_mid = A_X0_CM + 0.5 * A_W_CM
    ax_a = fig.add_axes(cm_box(x_mid - 0.5 * sw, PANELS_BOTTOM_CM + h_cm - sh, sw, sh))
    ax_a_top = fig.add_axes(cm_box(x_mid - 0.5 * tw, PANELS_BOTTOM_CM, tw, th))

    # b-e: 2 x 2 plots to the right
    x0_cm = render_w_cm + RENDER_GAP_CM
    w_cm = 0.5 * (FIG_W_CM - RIGHT_MARGIN_CM - x0_cm - COL_GAP_CM)
    row_h_cm = 0.5 * (h_cm - ROW_GAP_CM)
    x1_cm = x0_cm + w_cm + COL_GAP_CM
    y_top_cm = PANELS_BOTTOM_CM + row_h_cm + ROW_GAP_CM
    ax_b = fig.add_axes(cm_box(x0_cm, y_top_cm, w_cm, row_h_cm))
    ax_c = fig.add_axes(cm_box(x1_cm, y_top_cm, w_cm, row_h_cm), sharey=ax_b)
    ax_d = fig.add_axes(cm_box(x0_cm, PANELS_BOTTOM_CM, w_cm, row_h_cm))
    ax_e = fig.add_axes(cm_box(x1_cm, PANELS_BOTTOM_CM, w_cm, row_h_cm))

    images = [draw_render(ax_a, side), draw_render(ax_a_top, top)]
    y_gap = 0.5 * (ax_a.get_position().y0 + ax_a_top.get_position().y1)
    fig.text(x_mid / FIG_W_CM, y_gap, RENDER_CAPTION, ha="center", va="center",
             fontsize=plt.rcParams["axes.labelsize"])
    draw_delta(ax_b, fe)
    draw_phi(ax_c, fe)
    draw_conductivity(ax_d, md)
    draw_coordination(ax_e, md)

    for ax in (ax_b, ax_c, ax_d, ax_e):
        style_axes(ax)
    ax_d.minorticks_off()
    ax_d.xaxis.set_minor_locator(MultipleLocator(50))
    ax_e.xaxis.set_minor_locator(MultipleLocator(50))
    ax_c.set_ylabel(ax_b.get_ylabel())

    fig.align_ylabels([ax_b, ax_d])
    fig.align_ylabels([ax_c, ax_e])
    fig.text(0.0, ax_a.get_position().y1, "a", ha="left", va="top",
             fontproperties=PANEL_LABEL_FONT)
    add_column_labels(fig, (ax_b, ax_d), "bd")
    add_column_labels(fig, (ax_c, ax_e), "ce")
    add_layer_key(fig, ax_a, ax_d)

    fig.savefig(OUT.with_suffix(".png"), dpi=600, facecolor="white")
    # PDF: embed the renders unresampled (full resolution); text, axes and
    # curves stay vector graphics
    for im in images:
        im.set_interpolation("none")
    fig.savefig(OUT.with_suffix(".pdf"), dpi=600, facecolor="white")
    print(f"[DONE] Saved {OUT.with_suffix('.pdf')} and {OUT.with_suffix('.png')}")


if __name__ == "__main__":
    main()
