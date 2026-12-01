#!/usr/bin/env python3
"""
Figure 2: energetics and proton dynamics across the molecular -> atomic transition.

    header + phase bar (stable 0 K phase per pressure range)
    a  relative enthalpy ΔH            | c  bond-centre hopping mechanism
    b  conductivity σ                  | d  O-H coordination C_OH
       (a and b share the P axis)      | e  g_OH(r) at 500 GPa

Inputs (data/):
    enthalpy.dat            ΔH(P) of the candidate phases
    md_coh_sigma_goh.dat    C_OH, σ (block averages) and g_OH(r) from the MD
    a-Rh-BI_500GPa.xyz      a-Rh-BI ice structure at 500 GPa (panel c)

Outputs: Fig2.pdf, Fig2.png
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, Rectangle
from matplotlib.ticker import FixedLocator, MultipleLocator

HERE = Path(__file__).resolve().parent
ENTHALPY_DATA = HERE / "data" / "enthalpy.dat"
MD_DATA = HERE / "data" / "md_coh_sigma_goh.dat"
STRUCTURE_XYZ = HERE / "data" / "a-Rh-BI_500GPa.xyz"
OUT = HERE / "Fig2"


# ============================================================
# FIGURE KNOBS
# ============================================================

CM = 1.0 / 2.54
FIG_W_CM = 16.0
FIG_H_CM = 12.0

P_MAX = 500.0                  # everything plotted up to here
X_LIMITS = (100.0, 500.0)      # pressure axes end where the phase bar ends
TRANSPORT_CROSSOVER = 437.5    # dotted line in b and d

ENTHALPY_YLIM = (-145.0, 75.0)
UNCERTAINTY_MEV = 5.0

# enthalpy curves: stable path (bold) and other candidates (faded)
STABLE_LW, STABLE_MEW = 1.6, 0.95
FADED_LW, FADED_MEW = 1.2, 0.8
MARKER_MS = 3.7                # one marker size for a and the MD panels
FADE_AMOUNT = 0.35             # share of the phase colour that is kept (pre-mixed with white)
MARKER_SIZE_SCALE = {"p": 1.2, "<": 1.1, ">": 1.1}   # these look small at equal size
LEGEND_STABLE_KEYS = ("structure5", "structure9")
LEGEND_OTHER_KEYS = ("structure6", "structure7", "structure10")
LEGEND_OTHER_TITLE = "Other candidates"
LEGEND_A_ANCHOR = (0.33, 0.50)
LEGEND_A_COL_DX = 0.27

# MD curves
MD_LW, MD_MEW, MD_CAPSIZE = 1.6, 0.3, 1.2
SIGMA_YLIM = (1e-6, 1e2)
SUPERIONIC_SIGMA = 1.0         # S/cm; grey above
SHADE_COLOR = "#d6d6d6"
SUPERIONIC_TEXT_Y = 0.88       # axes fraction
R_MIN_OH, R_MAX_OH = 0.5, 3.0
RDF_LINEWIDTH = 1.6
MD_PRESSURE = 500              # pressure of c and e
EDGE_CLIP_PAD = 0.04           # axes fraction: markers on the x edges are not cut in half

# layout (cm)
LEFT_MARGIN_CM = 1.53
RIGHT_MARGIN_CM = 0.27
PANELS_TOP_CM = 1.60           # header + phase bar above a
PANELS_BOTTOM_CM = 1.0
A_B_GAP_CM = 0.12              # a and b share the pressure axis
RIGHT_W_CM = 4.40              # right column (c, d, e)
COL_GAP_CM = 1.45              # b right spine -> right column
TOP_PAD_CM = 0.30              # figure top -> c top
C_D_GAP_CM = 0.35
D_E_GAP_CM = 1.15              # d x-label
BAR_GAP_CM = 0.12              # a top -> phase bar
BAR_H_CM = 0.42

# mechanism c
MECH_OH_CUTOFF = 1.15         # Angstrom; O-H bonds drawn below this distance
MECH_WIDTH_A = 7.4             # Angstrom across the panel; height follows the aspect
MECH_O_RADIUS = 0.19           # Angstrom
MECH_H_RADIUS = 0.105
MECH_BOND_LW = 1.5
MECH_ARROW_RAD = 0.18
MECH_ARROW_LW = 1.5
MECH_CN_COLOR = "#008a8a"      # a-Rh-BI teal
MECH_CN_LABEL_OFFSET = (0, -17)   # points, from the highlighted O
MECH_LABEL_PT = 6.2
TRACK_COLOR = "#3f7a58"

# header above the phase bar (as in Fig1)
BRACKET_PAD_CM = 0.24
BRACKET_TICK_CM = 0.14
BRACKET_LW = 1.6
BRACKET_SPLIT_CM = 0.14
HEADER_PAD_CM = 0.62
HEADER_GAP_CM = 0.22
HEADER_GROUPS = [("Molecular", "intact"), ("Atomic", "symmetric")]
HEADER_ALIGN = ("left", "center")
HEADER_DX_CM = (0.0, 0.5)

O_COLORS = ("#5c0000", "#c41a1a", "#ff9a9a")         # edge, body, highlight
O_LOWER_COLORS = ("#0b0b66", "#3c3ce6", "#a9a9ff")   # lower-layer O in c
H_COLORS = ("#9a9a9a", "#e8e8e8", "#ffffff")
O_RADIUS_CM = 0.105
H_RADIUS_CM = 0.060
ICON_BOND_LW = 2.4
INK = "#111111"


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
HEADER_FONT = _font(10.0, bold=True)
PHASE_NAME_FONT = _font(8.0, bold=True)

PHASE_COLORS = {
    "structure5": "#daa41f",
    "structure6": "#7784A7",
    "structure7": "#C98791",
    "structure9": "#008a8a",
    "structure10": "#808000",
}
PHASE_MARKERS = {"structure5": "D", "structure6": "<", "structure7": ">",
                 "structure9": "o", "structure10": "p"}
PHASE_LABELS = {
    "structure5": "c-fSq-BI",
    "structure6": "d-c-fSq-BI",
    "structure7": "m-Rh-BI",
    "structure9": "a-Rh-BI",
    "structure10": "a-Ch-BI",
}
ALL_KEYS = ("structure5", "structure9", "structure10", "structure6", "structure7")
TEMP_COLORS = {300: "#22306b", 750: "#6c3a9e", 1000: "#c23f7a", 1250: "#f0693a"}

STRUCT_LINE = dict(color="#444444", lw=0.9, ls=(0, (3.0, 2.4)), zorder=2)
TRANSPORT_LINE = dict(color="#888888", lw=0.9, ls=(0, (1.0, 1.6)), zorder=2)


# ============================================================
# DATA
# ============================================================

def load_cache(path: Path) -> dict:
    """JSON with '#' comment lines on top."""
    lines = [l for l in path.read_text().splitlines() if not l.startswith("#")]
    return json.loads("\n".join(lines))


def interpolate_zero_crossing(x_values, y_values) -> float:
    for x1, x2, y1, y2 in zip(x_values, x_values[1:], y_values, y_values[1:]):
        if y1 == 0:
            return float(x1)
        if y1 * y2 < 0:
            return float(x1 + (0.0 - y1) * (x2 - x1) / (y2 - y1))
    raise ValueError("No zero crossing found.")


def clip_segment(x_values, y_values, left, right):
    x = np.asarray(x_values, dtype=float)
    y = np.asarray(y_values, dtype=float)
    mask = (x >= left) & (x <= right)
    xs, ys = list(x[mask]), list(y[mask])
    for boundary in (left, right):
        if boundary < x.min() or boundary > x.max() or np.any(np.isclose(x, boundary)):
            continue
        yb = float(np.interp(boundary, x, y))
        if boundary == left:
            xs.insert(0, boundary)
            ys.insert(0, yb)
        else:
            xs.append(boundary)
            ys.append(yb)
    return xs, ys


def truncate_enthalpy(delta_h, p_max):
    out = {}
    for key, d in delta_h.items():
        keep = [i for i, p in enumerate(d["pressure_GPa"]) if p <= p_max]
        out[key] = {k: [d[k][i] for i in keep] for k in ("pressure_GPa", "deltaH_meV")}
    return out


def series_by_temperature(rows, key, err_key):
    out = {}
    for T in sorted({int(r["temperature_K"]) for r in rows}):
        sub = sorted((r for r in rows if int(r["temperature_K"]) == T),
                     key=lambda r: r["pressure_GPa"])
        out[T] = (np.array([r["pressure_GPa"] for r in sub]),
                  np.array([r[key] for r in sub]),
                  np.array([r[err_key] for r in sub]))
    return out


def load_structure(path: Path) -> dict:
    """O and H positions and the in-plane box of an extended-XYZ file."""
    lines = path.read_text().splitlines()
    lattice = lines[1].split('Lattice="')[1].split('"')[0].split()
    rows = [l.split() for l in lines[2:2 + int(lines[0])]]
    pos = np.array([[float(v) for v in r[1:4]] for r in rows])
    sym = np.array([r[0] for r in rows])
    return {"O": pos[sym == "O"], "H": pos[sym == "H"],
            "box": np.array([float(lattice[0]), float(lattice[4])])}


# ============================================================
# HELPERS
# ============================================================

def style_axes(ax):
    ax.tick_params(which="both", direction="in", top=True, right=True, width=0.85)
    ax.minorticks_on()
    ax.tick_params(which="minor", length=1.6, width=0.6)


def add_column_labels(fig, axes, labels):
    """Panel letters at the top-left of each axes, aligned with the outermost y-label."""
    renderer = fig.canvas.get_renderer()
    to_fig = fig.transFigure.inverted()
    x = min(to_fig.transform(ax.get_tightbbox(renderer).p0)[0] for ax in axes)
    for ax, label in zip(axes, labels):
        fig.text(x, ax.get_position().y1, label, ha="left", va="top",
                 fontproperties=PANEL_LABEL_FONT)


def draw_sphere(canvas, x_cm, y_cm, r_cm, colors):
    """Shaded ball in figure cm, lit from the upper left like the VMD renders."""
    edge, body, highlight = (np.array(mcolors.to_rgb(c)) for c in colors)
    n_rings = 14
    for i in range(n_rings):
        t = i / (n_rings - 1)
        radius = r_cm * (1.0 - 0.82 * t)
        shift = 0.32 * r_cm * t
        color = (edge + (body - edge) * (t / 0.5) if t < 0.5
                 else body + (highlight - body) * ((t - 0.5) / 0.5))
        canvas.add_patch(Ellipse(
            ((x_cm - shift) / FIG_W_CM, (y_cm + shift) / FIG_H_CM),
            2.0 * radius / FIG_W_CM, 2.0 * radius / FIG_H_CM,
            facecolor=color, edgecolor="none", transform=canvas.transAxes, zorder=4 + 0.01 * i,
        ))


def draw_ball(ax, x, y, r, colors, zorder):
    """Shaded ball in data units (axes with equal aspect)."""
    edge, body, highlight = (np.array(mcolors.to_rgb(c)) for c in colors)
    n_rings = 14
    for i in range(n_rings):
        t = i / (n_rings - 1)
        shift = 0.32 * r * t
        color = (edge + (body - edge) * (t / 0.5) if t < 0.5
                 else body + (highlight - body) * ((t - 0.5) / 0.5))
        ax.add_patch(Circle((x - shift, y + shift), r * (1.0 - 0.82 * t),
                            facecolor=color, edgecolor="none", zorder=zorder + 0.001 * i))


def draw_icon(canvas, kind, x_cm, y_cm):
    """O-H...O ("intact") or O-H-O ("symmetric") motif."""
    if kind == "intact":
        xs = (O_RADIUS_CM, O_RADIUS_CM + 0.24, O_RADIUS_CM + 0.68)
        styles, widths = ("-", (0, (1.0, 1.1))), (ICON_BOND_LW, 1.3)
    else:
        xs = (O_RADIUS_CM, O_RADIUS_CM + 0.34, O_RADIUS_CM + 0.68)
        styles, widths = ("-", "-"), (ICON_BOND_LW, ICON_BOND_LW)
    for (xa, xb), style, lw in zip(((xs[0], xs[1]), (xs[1], xs[2])), styles, widths):
        canvas.plot([(x_cm + xa) / FIG_W_CM, (x_cm + xb) / FIG_W_CM],
                    [y_cm / FIG_H_CM] * 2, color=INK, lw=lw, ls=style,
                    solid_capstyle="butt", transform=canvas.transAxes, zorder=3)
    draw_sphere(canvas, x_cm + xs[0], y_cm, O_RADIUS_CM, O_COLORS)
    draw_sphere(canvas, x_cm + xs[2], y_cm, O_RADIUS_CM, O_COLORS)
    draw_sphere(canvas, x_cm + xs[1], y_cm, H_RADIUS_CM, H_COLORS)


def text_width_cm(fig, text, font):
    artist = fig.text(0.0, 0.0, text, fontproperties=font)
    width_px = artist.get_window_extent(fig.canvas.get_renderer()).width
    artist.remove()
    return width_px / fig.dpi * 2.54


# ============================================================
# PANELS
# ============================================================

def draw_phase_bar(ax, p1):
    for key, lo, hi in [("structure5", X_LIMITS[0], p1), ("structure9", p1, P_MAX)]:
        ax.axvspan(lo, hi, color=PHASE_COLORS[key], lw=0)
        ax.text(0.5 * (lo + hi), 0.5, PHASE_LABELS[key], ha="center",
                va="center_baseline", color="white", fontproperties=PHASE_NAME_FONT)
    ax.set_xlim(*X_LIMITS)
    ax.set_ylim(0, 1)
    ax.axis("off")


def draw_header(fig, canvas, ax_bar, p1):
    """Brackets over the molecular / atomic range with heading and icon."""
    def x_cm(p):
        x_disp = ax_bar.transData.transform((p, 0.0))[0]
        return fig.transFigure.inverted().transform((x_disp, 0.0))[0] * FIG_W_CM

    bar_top_cm = ax_bar.get_position().y1 * FIG_H_CM
    bracket_y = bar_top_cm + BRACKET_PAD_CM
    header_y = bar_top_cm + HEADER_PAD_CM
    icon_width = 2 * O_RADIUS_CM + 0.68
    ranges = [(x_cm(X_LIMITS[0]), x_cm(p1) - BRACKET_SPLIT_CM),
              (x_cm(p1) + BRACKET_SPLIT_CM, x_cm(P_MAX))]

    for (heading, icon), (x0, x1), align, dx in zip(HEADER_GROUPS, ranges,
                                                    HEADER_ALIGN, HEADER_DX_CM):
        canvas.plot(
            [x0 / FIG_W_CM, x0 / FIG_W_CM, x1 / FIG_W_CM, x1 / FIG_W_CM],
            [(bracket_y - BRACKET_TICK_CM) / FIG_H_CM, bracket_y / FIG_H_CM,
             bracket_y / FIG_H_CM, (bracket_y - BRACKET_TICK_CM) / FIG_H_CM],
            color=INK, lw=BRACKET_LW, solid_joinstyle="miter",
            transform=canvas.transAxes, clip_on=False,
        )
        w_head = text_width_cm(fig, heading, HEADER_FONT)
        if align == "left":
            x = x0
        else:
            x = 0.5 * (x0 + x1) - 0.5 * (w_head + HEADER_GAP_CM + icon_width)
        x += dx
        canvas.text(x / FIG_W_CM, header_y / FIG_H_CM, heading, ha="left",
                    va="center_baseline", fontproperties=HEADER_FONT, color=INK)
        draw_icon(canvas, icon, x + w_head + HEADER_GAP_CM, header_y + 0.02)


def stable_style(key):
    color = PHASE_COLORS[key]
    return dict(color=color, lw=STABLE_LW, marker=PHASE_MARKERS[key], ms=MARKER_MS,
                mfc="white", mec=color, mew=STABLE_MEW)


def faded_style(key):
    marker = PHASE_MARKERS[key]
    rgb = np.array(mcolors.to_rgb(PHASE_COLORS[key]))
    color = 1.0 - FADE_AMOUNT * (1.0 - rgb)
    return dict(color=color, lw=FADED_LW, marker=marker,
                ms=MARKER_MS * MARKER_SIZE_SCALE.get(marker, 1.0),
                mfc="white", mec=color, mew=FADED_MEW)


def add_enthalpy_legend(ax):
    """Two columns: stable path (blank title, so the rows line up) | other candidates."""
    common = dict(loc="upper left", frameon=False, handlelength=1.8,
                  handletextpad=0.6, labelspacing=0.3, borderaxespad=0.0,
                  title_fontsize=plt.rcParams["legend.fontsize"], alignment="left")
    stable = [Line2D([0], [0], **stable_style(k), label=PHASE_LABELS[k])
              for k in LEGEND_STABLE_KEYS]
    other = [Line2D([0], [0], **faded_style(k), label=PHASE_LABELS[k])
             for k in LEGEND_OTHER_KEYS]
    x0, y0 = LEGEND_A_ANCHOR
    ax.add_artist(ax.legend(handles=stable, title=" ", bbox_to_anchor=(x0, y0), **common))
    ax.legend(handles=other, title=LEGEND_OTHER_TITLE,
              bbox_to_anchor=(x0 + LEGEND_A_COL_DX, y0), **common)


def draw_enthalpy(ax, delta_h, p1):
    ax.axhspan(-UNCERTAINTY_MEV, UNCERTAINTY_MEV, color="#D8D8D8", alpha=0.45, lw=0, zorder=0)
    ax.axhline(0.0, color="#555555", lw=0.7, ls="--", zorder=1)
    for key in ALL_KEYS:
        d = delta_h[key]
        ax.plot(d["pressure_GPa"], d["deltaH_meV"], **faded_style(key),
                solid_joinstyle="round", zorder=3)
    for key, lo, hi in [("structure5", 100.0, p1), ("structure9", p1, P_MAX)]:
        xs, ys = clip_segment(delta_h[key]["pressure_GPa"], delta_h[key]["deltaH_meV"], lo, hi)
        ax.plot(xs, ys, **stable_style(key), zorder=8)
    ax.set_ylim(*ENTHALPY_YLIM)
    ax.set_ylabel(r"$\Delta H$ (meV/H$_2$O)")
    add_enthalpy_legend(ax)


def draw_conductivity(ax, sigma, p1):
    ax.set_yscale("log")
    ax.set_ylim(*SIGMA_YLIM)
    ax.yaxis.set_major_locator(FixedLocator(10.0 ** np.arange(-6, 3, 2)))
    ax.axhspan(SUPERIONIC_SIGMA, SIGMA_YLIM[1], color=SHADE_COLOR, lw=0, zorder=0)
    ax.text(0.5 * (p1 + TRANSPORT_CROSSOVER), SUPERIONIC_TEXT_Y, "Superionic",
            transform=ax.get_xaxis_transform(), ha="center", va="center",
            fontproperties=PHASE_NAME_FONT, color=INK, zorder=6)
    for T, (P, y, ye) in sigma.items():
        ax.errorbar(P, np.clip(y, 1e-20, None), yerr=ye, fmt="o-", lw=MD_LW, ms=MARKER_MS,
                    capsize=MD_CAPSIZE, color=TEMP_COLORS[T], mec="black", mew=MD_MEW, zorder=5)
    ax.axvline(TRANSPORT_CROSSOVER, **TRANSPORT_LINE)
    ax.set_ylabel(r"Conductivity $\sigma$ (S cm$^{-1}$)")
    ax.set_xlabel(r"Lateral pressure $P_\parallel$ (GPa)")


def draw_coordination(ax, coh):
    for T, (P, y, ye) in coh.items():
        ax.errorbar(P, y, yerr=ye, fmt="o-", lw=MD_LW, ms=MARKER_MS, capsize=MD_CAPSIZE,
                    color=TEMP_COLORS[T], mec="black", mew=MD_MEW, label=f"{T} K", zorder=5)
    ax.axvline(TRANSPORT_CROSSOVER, **TRANSPORT_LINE)
    ax.set_ylabel(r"$C_{\mathrm{OH}}$")
    ax.set_xlabel(r"$P_\parallel$ (GPa)")
    leg = ax.legend(loc="lower right", ncol=1, handlelength=1.5, labelspacing=0.2,
                    borderaxespad=0.4, frameon=True)
    leg.get_frame().set(facecolor="white", edgecolor="none", alpha=1.0)
    leg.set_zorder(10)


def draw_goh(ax, rdf_oh):
    for key, d in rdf_oh.items():
        T = int(key)
        ax.plot(d["r"], d["g"], color=TEMP_COLORS[T], lw=RDF_LINEWIDTH, label=f"{T} K")
    ax.set_xlim(R_MIN_OH, R_MAX_OH)
    ax.set_ylim(bottom=0)
    ax.yaxis.set_major_locator(MultipleLocator(10))
    ax.set_xlabel(r"$r$ ($\mathrm{\AA}$)")
    ax.set_ylabel(r"$g_{\mathrm{OH}}(r)$")


def draw_mechanism(ax, st):
    """Top view of the a-Rh-BI ice structure at 500 GPa, O coloured
    by layer; every O has exactly 3 H within the O-H cutoff (one O is
    highlighted: C_OH = 3). On top, a hop path along the H sites: the H swings
    about one O of its O-H-O bond onto that O's other H site, then about the
    next O, and finally down onto a site between two lower-layer O."""
    O3, H3, box = st["O"], st["H"], st["box"]
    cutoff = MECH_OH_CUTOFF
    upper = O3[:, 2] > O3[:, 2].mean()

    def wrap(v):
        return v - box * np.round(v / box)

    def oh(k, i):
        dxy = wrap(H3[k, :2] - O3[i, :2])
        return np.hypot(np.linalg.norm(dxy), H3[k, 2] - O3[i, 2])

    bonded = {k: [i for i in range(len(O3)) if oh(k, i) < cutoff] for k in range(len(H3))}

    # path: shared site of an upper O -> its top site -> its other shared site
    # -> the next shared sites along the chain -> shared site between two lower O
    ups = np.where(upper)[0]
    o_s = ups[np.argmin(np.linalg.norm(wrap(O3[ups, :2] - 0.5 * box), axis=1))]
    p_s = O3[o_s, :2].copy()

    def h_sites(i, p_i):
        """(H index, unwrapped xy, other O or None) of the H bonded to O i."""
        out = []
        for k, os in bonded.items():
            if i in os:
                other = [o for o in os if o != i]
                out.append((k, p_i + wrap(H3[k, :2] - O3[i, :2]), other[0] if other else None))
        return out

    def shared_right(i, p_i):
        return max([t for t in h_sites(i, p_i) if t[2] is not None], key=lambda t: t[1][0])

    def next_o(site):
        k, p_site, o = site
        return o, p_site + wrap(O3[o, :2] - H3[k, :2])

    sh_s = [t for t in h_sites(o_s, p_s) if t[2] is not None]
    top_s = [t for t in h_sites(o_s, p_s) if t[2] is None][0]
    a0 = min(sh_s, key=lambda t: t[1][0])
    a1 = shared_right(o_s, p_s)
    o_n, p_n = next_o(a1)
    a2 = shared_right(o_n, p_n)
    o_m, p_m = next_o(a2)
    a3 = shared_right(o_m, p_m)
    low_shared = [a3[1] + wrap(H3[k, :2] - H3[a3[0], :2])
                  for k, os in bonded.items() if len(os) == 2 and not upper[os[0]]]
    a_low = min(low_shared, key=lambda q: np.linalg.norm(q - a3[1]))

    sites = [a0[1], top_s[1], a1[1], a2[1], a3[1], a_low]
    pivots = [p_s, p_s, p_n, p_m, None]     # None: straight step between the layers

    # rotate so that the path runs left -> right, centred on it
    v = a2[1] - a0[1]
    c, s = v / np.linalg.norm(v)
    rot = np.array([[c, s], [-s, c]])
    rel = np.array([rot @ (p - sites[0]) for p in sites])
    mid = sites[0] + rot.T @ (0.5 * (rel.min(axis=0) + rel.max(axis=0)))

    def view(p):
        return rot @ (p - mid)

    w, h = ax.get_position().width * FIG_W_CM, ax.get_position().height * FIG_H_CM
    half_x = 0.5 * MECH_WIDTH_A
    half_y = half_x * h / w
    reach = np.hypot(half_x, half_y) + 1.2

    shifts = [np.array([sx * box[0], sy * box[1]]) for sx in (-1, 0, 1) for sy in (-1, 0, 1)]
    o_images = []
    for i in range(len(O3)):
        base_xy = mid + wrap(O3[i, :2] - mid)
        for sh in shifts:
            q = base_xy + sh
            if np.linalg.norm(q - mid) < reach:
                o_images.append((i, q))

    Z_LOWER, Z_UPPER = 1.0, 3.0
    drawn = set()
    for i, q in o_images:
        z = Z_UPPER if upper[i] else Z_LOWER
        for k in range(len(H3)):
            if i not in bonded[k]:
                continue
            ph = q + wrap(H3[k, :2] - O3[i, :2])
            p0, p1 = view(q), view(ph)
            ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color=INK, lw=MECH_BOND_LW,
                    solid_capstyle="butt", zorder=z)
            key = (k, round(float(ph[0]), 1), round(float(ph[1]), 1))
            if key not in drawn:
                drawn.add(key)
                draw_ball(ax, *p1, MECH_H_RADIUS, H_COLORS, zorder=z + 0.2)
    for i, q in o_images:
        draw_ball(ax, *view(q), MECH_O_RADIUS, O_COLORS if upper[i] else O_LOWER_COLORS,
                  zorder=(Z_UPPER if upper[i] else Z_LOWER) + 0.5)

    # one upper O away from the path, its 3 O-H bonds in the a-Rh-BI colour
    path_o = {o_s, o_n, o_m}
    stops = [view(p) for p in sites]
    best, best_d = None, -1.0
    for i, q in o_images:
        v_q = view(q)
        if not upper[i] or i in path_o:
            continue
        if abs(v_q[0]) > half_x - 1.1 or abs(v_q[1]) > half_y - 1.0:
            continue
        d_path = min(np.linalg.norm(v_q - st) for st in stops)
        if d_path > best_d:
            best, best_d = (i, q), d_path
    if best is not None:
        i, q = best
        for k in range(len(H3)):
            if i in bonded[k]:
                ph = view(q + wrap(H3[k, :2] - O3[i, :2]))
                ax.plot([view(q)[0], ph[0]], [view(q)[1], ph[1]], color=MECH_CN_COLOR,
                        lw=MECH_BOND_LW * 1.15, solid_capstyle="butt", zorder=Z_UPPER + 0.15)
        ax.annotate(r"$C_{\mathrm{OH}}$ = 3", view(q), xytext=MECH_CN_LABEL_OFFSET,
                    textcoords="offset points", ha="center", va="center",
                    fontsize=MECH_LABEL_PT, color=MECH_CN_COLOR, zorder=8,
                    bbox=dict(boxstyle="round,pad=0.25", facecolor="white",
                              edgecolor=MECH_CN_COLOR, linewidth=0.8))

    # the moving H: ring around each site it passes, filled at the end
    for k, cen in enumerate(stops):
        face = TRACK_COLOR if k == len(stops) - 1 else "none"
        ax.add_patch(Circle(cen, MECH_H_RADIUS * 1.35, facecolor=face,
                            edgecolor=TRACK_COLOR, lw=1.0, zorder=7))
    for p0, p1, piv in zip(stops, stops[1:], pivots):
        # bend each arrow away from the O it swings about
        a = p1 - p0
        b = (view(piv) - p0) if piv is not None else np.zeros(2)
        side = 0.0 if piv is None else np.sign(a[0] * b[1] - a[1] * b[0])
        ax.add_patch(FancyArrowPatch(
            p0, p1, connectionstyle=f"arc3,rad={side * MECH_ARROW_RAD}",
            arrowstyle="-|>,head_length=4.0,head_width=2.4", mutation_scale=1.0,
            color=TRACK_COLOR, lw=MECH_ARROW_LW, shrinkA=3.0, shrinkB=3.6,
            capstyle="round", zorder=6,
        ))

    ax.set_xlim(-half_x, half_x)
    ax.set_ylim(-half_y, half_y)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)


# ============================================================
# MAIN
# ============================================================

def main():
    delta_h = truncate_enthalpy(load_cache(ENTHALPY_DATA)["delta_H"], P_MAX)
    md = load_cache(MD_DATA)
    md["cond_coord"] = [r for r in md["cond_coord"] if r["pressure_GPa"] <= P_MAX]
    # c-fSq-BI -> a-Rh-BI transition pressure
    p1 = interpolate_zero_crossing(delta_h["structure5"]["pressure_GPa"],
                                   delta_h["structure5"]["deltaH_meV"])
    coh = series_by_temperature(md["cond_coord"], "coh_mean", "coh_err")
    sigma = series_by_temperature(md["cond_coord"], "sigma_mean", "sigma_err")
    structure = load_structure(STRUCTURE_XYZ)

    fig = plt.figure(figsize=(FIG_W_CM * CM, FIG_H_CM * CM), facecolor="white")

    def cm_box(bx, by, bw, bh):
        return [bx / FIG_W_CM, by / FIG_H_CM, bw / FIG_W_CM, bh / FIG_H_CM]

    # left column: header + phase bar, a and b (equal heights, shared P axis)
    x0 = LEFT_MARGIN_CM
    x_r = FIG_W_CM - RIGHT_MARGIN_CM - RIGHT_W_CM
    w_l = x_r - COL_GAP_CM - x0
    h_l = 0.5 * (FIG_H_CM - PANELS_TOP_CM - PANELS_BOTTOM_CM - A_B_GAP_CM)
    a_y0 = FIG_H_CM - PANELS_TOP_CM - h_l
    ax_a = fig.add_axes(cm_box(x0, a_y0, w_l, h_l))
    ax_bar = fig.add_axes(cm_box(x0, a_y0 + h_l + BAR_GAP_CM, w_l, BAR_H_CM))
    ax_b = fig.add_axes(cm_box(x0, PANELS_BOTTOM_CM, w_l, h_l), sharex=ax_a)

    # right column: c, d, e (equal heights; e bottom level with b)
    h_r = (FIG_H_CM - TOP_PAD_CM - PANELS_BOTTOM_CM - C_D_GAP_CM - D_E_GAP_CM) / 3.0
    c_y0 = FIG_H_CM - TOP_PAD_CM - h_r
    d_y0 = c_y0 - C_D_GAP_CM - h_r
    ax_c = fig.add_axes(cm_box(x_r, c_y0, RIGHT_W_CM, h_r))
    ax_d = fig.add_axes(cm_box(x_r, d_y0, RIGHT_W_CM, h_r))
    ax_e = fig.add_axes(cm_box(x_r, PANELS_BOTTOM_CM, RIGHT_W_CM, h_r))

    draw_phase_bar(ax_bar, p1)
    draw_enthalpy(ax_a, delta_h, p1)
    draw_conductivity(ax_b, sigma, p1)
    draw_mechanism(ax_c, structure)
    draw_coordination(ax_d, coh)
    draw_goh(ax_e, md["rdf_oh"])

    for ax in (ax_a, ax_b, ax_d):
        ax.axvline(p1, **STRUCT_LINE)
        ax.set_xlim(*X_LIMITS)
        style_axes(ax)
        # points sit on the x edges: clip to a box widened in x only, so edge
        # markers stay whole while curves leaving the y-range stay clipped
        clip = Rectangle((-EDGE_CLIP_PAD, 0.0), 1.0 + 2 * EDGE_CLIP_PAD, 1.0,
                         transform=ax.transAxes, visible=False)
        ax.add_patch(clip)
        for artist in list(ax.lines) + list(ax.collections):
            if artist.get_clip_on():
                artist.set_clip_path(clip)
    ax_a.tick_params(labelbottom=False)
    ax_a.yaxis.set_major_locator(MultipleLocator(50))
    ax_b.minorticks_off()
    ax_b.xaxis.set_minor_locator(MultipleLocator(25))
    ax_d.xaxis.set_major_locator(MultipleLocator(100))
    ax_d.xaxis.set_minor_locator(MultipleLocator(50))
    ax_d.yaxis.set_major_locator(MultipleLocator(0.2))
    style_axes(ax_e)
    ax_e.xaxis.set_major_locator(MultipleLocator(0.5))
    # c and e are both at 500 GPa
    ax_e.text(0.96, 0.92, rf"$P_\parallel$ = {MD_PRESSURE} GPa", transform=ax_e.transAxes,
              ha="right", va="top", fontsize=plt.rcParams["axes.labelsize"])

    fig.align_ylabels([ax_a, ax_b])
    add_column_labels(fig, (ax_a, ax_b), "ab")
    add_column_labels(fig, (ax_c, ax_d, ax_e), "cde")

    canvas = fig.add_axes([0.0, 0.0, 1.0, 1.0], zorder=-1)
    canvas.set_xlim(0, 1)
    canvas.set_ylim(0, 1)
    canvas.axis("off")
    draw_header(fig, canvas, ax_bar, p1)

    fig.savefig(OUT.with_suffix(".pdf"), dpi=600, facecolor="white")
    fig.savefig(OUT.with_suffix(".png"), dpi=600, facecolor="white")
    print(f"[DONE] Saved {OUT.with_suffix('.pdf')} and {OUT.with_suffix('.png')}")


if __name__ == "__main__":
    main()
