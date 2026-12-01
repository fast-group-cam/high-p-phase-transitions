#!/usr/bin/env python3
"""
Figure 4: band gap and electronic structure under implicit and explicit confinement.

    a   band gap vs lateral pressure: implicit phases (0 K), a-Rh-BI at 1250 K,
        explicit diamond-anvil cell, and 500 GPa references; arrows give the
        gap differences at 500 GPa
    b   DOS at 500 GPa (total + O-projected): implicit a-Rh-BI | explicit cell
    c   Gamma-point VBM of the explicit cell, |psi|^2 isosurface enclosing 50 %
        (renders/vbm_top.png, renders/vbm_side.png from render_all.sh)

Inputs: data/ (see README.md). Outputs: Fig4.pdf, Fig4.png
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.font_manager import FontProperties
from matplotlib.legend import Legend

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
IMPLICIT_DATA = DATA / "implicit.json"
EXPLICIT_GAP_FILE = DATA / "gap_explicit.dat"
EXPLICIT_DOS_FILE = DATA / "dos_explicit_500GPa.dat"
STATE_IMGS = [HERE / "renders" / "vbm_top.png", HERE / "renders" / "vbm_side.png"]
OUT = HERE / "Fig4"


# ============================================================
# SETTINGS
# ============================================================

SPECIAL = "atomic_rhombic_1250K"
LABELS = {
    "centered_square": "c-fSq-BI",
    "dis_centered_square": "d-c-fSq-BI",
    "mol_rhombic": "m-Rh-BI",
    "atomic_rhombic": "a-Rh-BI",
    "hex_ring": "a-Ch-BI",
    SPECIAL: "a-Rh-BI, 1250 K",
}
STYLE = {
    "centered_square": dict(color="goldenrod", marker="h"),
    "dis_centered_square": dict(color="navy", marker="<"),
    "mol_rhombic": dict(color="crimson", marker=">"),
    "atomic_rhombic": dict(color="darkcyan", marker="8"),
    "hex_ring": dict(color="olive", marker="p"),
    SPECIAL: dict(color="black", marker="o"),
}
LEGEND_ANCHOR_GPA = 100.0      # legend ordered by the gap at this pressure

GAP_YMIN, GAP_YMAX = -0.10, 9.4
GAP_XMAX_PAD_GPA = 10.0        # room right of the last point; labels widen it if needed

EXPLICIT_LABEL = "Explicit"
EXPLICIT_COLOR = "#d95f02"
# single 500 GPa reference points: (file, label, style); later ones on top
REFERENCE_POINTS = [
    (DATA / "gap_bulk_water.dat", r"Bulk H$_2$O (ref.)",
     dict(color="#1f78b4", marker="*", markersize=8.0, markerfacecolor="#1f78b4")),
    (DATA / "gap_bulk_diamond.dat", "Bulk diamond",
     dict(color="0.25", marker="D", markersize=6.4, markerfacecolor="none")),
    (DATA / "gap_F_terminated_diamond.dat", "F-terminated diamond",   # anvils without water
     dict(color="#7b3294", marker="s", markersize=3.0, markerfacecolor="#7b3294")),
]

# grey "lowest-enthalpy phase" path: (phase, pressure where it hands over; None = to the end)
HIGHLIGHT_PATH = [("centered_square", None), ("atomic_rhombic", 525.0), ("hex_ring", None)]
HIGHLIGHT_PATH_LABEL = "Lowest-enthalpy phase (implicit)"
HIGHLIGHT_PATH_TOL = 1.0e-6

# gap differences at 500 GPa, drawn as vertical double arrows. src/dst: a phase
# key, "explicit" or a reference-point file stem; x = arrow position (GPa);
# label on `side` at height ty (None = middle of the arrow); pad_lo / pad_hi =
# gap (eV) between the arrow tips and the two levels
DELTA_PRESSURE_GPA = 500.0
DELTA_UPPER_PAD_LO = 0.38      # clears the orange line at 533 GPa, keeps the heads level
DELTAS = [
    dict(src=SPECIAL, dst="explicit", x=500.0, side="right", ty=0.95, pad_lo=0.15),
    dict(src="explicit", dst="gap_bulk_diamond", x=500.0, side="left", ty=None,
         pad_lo=DELTA_UPPER_PAD_LO, pad_hi=0.30),
    dict(src="explicit", dst="gap_bulk_water", x=533.0, side="right", ty=None,
         pad_lo=DELTA_UPPER_PAD_LO, pad_hi=0.0),
]
DELTA_LABEL_GAP_PT = 4.5
DELTA_LABEL_FMT = "{value:.1f} eV"
DELTA_COLOR = "#111111"
DELTA_FONTSIZE = 6.8
DELTA_ARROW_LW = 0.9
DELTA_HEAD_SCALE = 9.0
DELTA_MARKER_CLEARANCE_EV = 0.17
DELTA_SPINE_MARGIN_CM = 0.10

# DOS panels
ELEC_EMIN, ELEC_EMAX = -4.0, 4.0
IMPLICIT_COLOR = STYLE["atomic_rhombic"]["color"]
DOS_STYLE = {
    "total": dict(label="DOS", color="#111111", linestyle="-", linewidth=1.75, alpha=0.70),
    "O": dict(label="O DOS", linestyle=(0, (2.0, 0.75)), linewidth=1.65, alpha=1.0),
}
SHADE_VALENCE_ALPHA = 0.25     # fill under the occupied O DOS
FERMI_LINE_STYLE = dict(color="black", lw=0.8, ls="--")
DOS_XPAD_FRACTION = 0.035

# panel c
STATE_TITLE = r"VBM at $\Gamma$"
STATE_XLABEL_PARTS = [("Explicit", EXPLICIT_COLOR, True), ("diamond anvil", "#111111", False)]

# layout (cm): one row a | b (implicit, explicit) | c
CM = 1.0 / 2.54
FIG_W_CM, FIG_H_CM = 18.0, 8.5
OUT_DPI = 1200
PANEL_BOTTOM_CM = 1.15
PANEL_H_CM = 6.55
GAP_LEFT_CM = 1.05             # a takes whatever width is left
GAP_TO_DOS_CM = 1.35
DOS_W_CM = 2.60                # each DOS panel
DOS_PAIR_GAP_CM = 0.18
DOS_TO_STATE_CM = 0.30
STATE_IMG_GAP_CM = 0.15        # min. gap between the two renders in c
STATE_W_MAX_CM = 4.15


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
TITLE_FONT = _font(8.2, bold=True)


# ============================================================
# DATA
# ============================================================

def read_gap_table(path: Path):
    """Rows of (pressure, gap, stderr); stderr is nan when given as 'none'."""
    rows = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        p = s.split()
        rows.append((float(p[0]), float(p[1]), float("nan") if p[2].lower() == "none" else float(p[2])))
    return sorted(rows)


def load_explicit_dos(path: Path):
    """{"total": (E, DOS), "O": (E, DOS)} within the plotted energy window."""
    arr = np.loadtxt(path, comments="#")
    E = arr[:, 0]
    mask = (E >= ELEC_EMIN) & (E <= ELEC_EMAX)
    return {"total": (E[mask], arr[mask, 1]), "O": (E[mask], arr[mask, 2])}


def load_implicit_dos(implicit):
    return {k: (np.array(v["E_minus_mu_eV"]), np.array(v["dos"]))
            for k, v in implicit["dos_500GPa"].items()}


# ============================================================
# LAYOUT
# ============================================================

def make_axes(fig):
    def cm_box(x0, y0, w, h):
        return [x0 / FIG_W_CM, y0 / FIG_H_CM, w / FIG_W_CM, h / FIG_H_CM]

    y0, h = PANEL_BOTTOM_CM, PANEL_H_CM
    # c: two renders at the same width; top one flush with the top, side view
    # flush with the bottom, spare height between them
    inv_aspects = [mpimg.imread(p).shape[0] / mpimg.imread(p).shape[1] for p in STATE_IMGS]
    w_c = min((h - STATE_IMG_GAP_CM) / sum(inv_aspects), STATE_W_MAX_CM)
    h_top, h_side = (w_c * r for r in inv_aspects)
    x_c = FIG_W_CM - 0.05 - w_c

    gap_w = x_c - DOS_TO_STATE_CM - 2 * DOS_W_CM - DOS_PAIR_GAP_CM - GAP_TO_DOS_CM - GAP_LEFT_CM
    x = GAP_LEFT_CM
    ax_gap = fig.add_axes(cm_box(x, y0, gap_w, h))
    x += gap_w + GAP_TO_DOS_CM
    ax_dos = fig.add_axes(cm_box(x, y0, DOS_W_CM, h))
    x += DOS_W_CM + DOS_PAIR_GAP_CM
    ax_dos_explicit = fig.add_axes(cm_box(x, y0, DOS_W_CM, h), sharey=ax_dos)
    ax_state_top = fig.add_axes(cm_box(x_c, y0 + h - h_top, w_c, h_top))
    ax_state_side = fig.add_axes(cm_box(x_c, y0, w_c, h_side))
    return ax_gap, ax_dos, ax_dos_explicit, [ax_state_top, ax_state_side]


# ============================================================
# PANEL A
# ============================================================

def gap_at(vals, target):
    """Gap of a series at the pressure closest to `target` (legend order)."""
    return min(vals, key=lambda pg: abs(pg[0] - target))[1]


def build_highlight_path(gap_data):
    """Follow each phase from where the previous one stopped up to its switch pressure."""
    xs, ys = [], []
    p_start = -float("inf")
    for name, p_end in HIGHLIGHT_PATH:
        p_stop = float("inf") if p_end is None else float(p_end)
        seg = [(p, g) for p, g in sorted(gap_data[name])
               if p_start - HIGHLIGHT_PATH_TOL <= p <= p_stop + HIGHLIGHT_PATH_TOL]
        xs.extend(p for p, _ in seg)
        ys.extend(g for _, g in seg)
        p_start = seg[-1][0]
    return np.array(xs), np.array(ys)


def plot_gap(ax, implicit):
    gap_data = implicit["gap_eV"]
    special = implicit["gap_1250K_eV"]
    for name in sorted(gap_data, key=lambda n: gap_at(gap_data[n], LEGEND_ANCHOR_GPA),
                       reverse=True):
        vals = gap_data[name]
        ax.plot([p for p, _ in vals], [g for _, g in vals], color=STYLE[name]["color"],
                marker=STYLE[name]["marker"], markerfacecolor="none", markeredgewidth=0.9,
                linewidth=1.8, markersize=4.2, label=LABELS[name])

    ax.errorbar([p for p, _, _ in special], [m for _, m, _ in special],
                yerr=[s for _, _, s in special], color=STYLE[SPECIAL]["color"],
                marker=STYLE[SPECIAL]["marker"], markerfacecolor="white", markeredgewidth=0.9,
                markersize=4.4, linewidth=1.8, capsize=2.2, label=LABELS[SPECIAL])

    explicit_rows = read_gap_table(EXPLICIT_GAP_FILE)
    explicit_handle = ax.errorbar(
        [p for p, _, _ in explicit_rows], [g for _, g, _ in explicit_rows],
        yerr=[0.0 if math.isnan(e) else e for _, _, e in explicit_rows],
        color=EXPLICIT_COLOR, marker="s", markerfacecolor="white", markeredgewidth=0.9,
        markersize=4.0, linewidth=1.8, capsize=2.2, label="_nolegend_", zorder=3)

    ref_handles, ref_labels, ref_values = [], [], {}
    for i, (path, label, style) in enumerate(REFERENCE_POINTS):
        for j, (p, g, _) in enumerate(read_gap_table(path)):
            h, = ax.plot([p], [g], linestyle="none", markeredgewidth=0.9,
                         label="_nolegend_", zorder=5 + i, **style)
            ref_values.setdefault(path.stem, {})[p] = g
            if j == 0:
                ref_handles.append(h)
                ref_labels.append(label)

    ax.set_xlabel(r"Lateral pressure $P_\parallel$ (GPa)")
    ax.set_ylabel("Band gap (eV)")
    ax.set_ylim(GAP_YMIN, GAP_YMAX)
    all_x = [p for vals in gap_data.values() for p, _ in vals]
    all_x += [p for p, _, _ in special] + [p for p, _, _ in explicit_rows]
    ax.set_xlim(min(all_x) - 10, max(all_x) + GAP_XMAX_PAD_GPA)

    x, y = build_highlight_path(gap_data)
    highlight_line, = ax.plot(x, y, color="0.45", alpha=0.30, linewidth=5.5,
                              solid_capstyle="round", solid_joinstyle="round",
                              zorder=1.5, label="_nolegend_")

    # top-left legend: implicit curves; the highlight gets its own row under it
    main_legend = ax.legend(loc="upper left", bbox_to_anchor=(0.02, 0.98), ncol=1,
                            columnspacing=1.0, fontsize=6.8, handlelength=1.45,
                            labelspacing=0.30, markerfirst=True, borderaxespad=0.25)
    ax.figure.canvas.draw()
    box = main_legend.get_window_extent().transformed(ax.transAxes.inverted())
    ax.add_artist(Legend(ax, [highlight_line], [HIGHLIGHT_PATH_LABEL], loc="upper left",
                         bbox_to_anchor=(box.x0, box.y0), bbox_transform=ax.transAxes,
                         borderaxespad=0.0, fontsize=6.8, handlelength=1.45, frameon=False))

    # bottom-left legend: explicit curve + 500 GPa reference points
    ax.add_artist(Legend(ax, [explicit_handle] + ref_handles, [EXPLICIT_LABEL] + ref_labels,
                         loc="lower left", bbox_to_anchor=(0.02, 0.02),
                         bbox_transform=ax.transAxes, fontsize=6.8, handlelength=1.45,
                         labelspacing=0.30, borderaxespad=0.25, frameon=False))

    values = {name: dict(vals) for name, vals in gap_data.items()}
    values["explicit"] = {p: g for p, g, _ in explicit_rows}
    values[SPECIAL] = {p: m for p, m, _ in special}
    values.update(ref_values)
    add_gap_deltas(ax, values)
    ax.minorticks_on()


def add_gap_deltas(ax, values):
    """Vertical double arrows with the gap difference between two series."""
    labels = []
    for d in DELTAS:
        y0 = values[d["src"]][DELTA_PRESSURE_GPA]
        y1 = values[d["dst"]][DELTA_PRESSURE_GPA]
        lo, hi = sorted((y0, y1))
        x = d["x"]
        ax.annotate("", xy=(x, hi - d.get("pad_hi", DELTA_MARKER_CLEARANCE_EV)),
                    xytext=(x, lo + d.get("pad_lo", DELTA_MARKER_CLEARANCE_EV)),
                    arrowprops=dict(arrowstyle="<->", color=DELTA_COLOR, lw=DELTA_ARROW_LW,
                                    shrinkA=0, shrinkB=0, mutation_scale=DELTA_HEAD_SCALE),
                    zorder=6)
        right = d["side"] == "right"
        labels.append(ax.annotate(
            DELTA_LABEL_FMT.format(value=abs(y1 - y0)),
            xy=(x, 0.5 * (lo + hi) if d["ty"] is None else d["ty"]),
            xytext=(DELTA_LABEL_GAP_PT if right else -DELTA_LABEL_GAP_PT, 0.0),
            textcoords="offset points", ha="left" if right else "right", va="center",
            fontsize=DELTA_FONTSIZE, color=DELTA_COLOR, zorder=7))
    fit_labels_in_xrange(ax, labels)


def fit_labels_in_xrange(ax, labels):
    """Widen the x axis until every right-hand label ends DELTA_SPINE_MARGIN_CM
    before the right spine; the tick positions are kept."""
    left_aligned = [t for t in labels if t.get_ha() == "left"]
    if not left_aligned:
        return
    fig = ax.figure
    ticks = [t for t in ax.get_xticks() if ax.get_xlim()[0] <= t <= ax.get_xlim()[1]]
    renderer = fig.canvas.get_renderer()
    margin_px = DELTA_SPINE_MARGIN_CM / 2.54 * fig.dpi
    x0, x1 = ax.get_xlim()
    p_ax = ax.bbox.width
    gap_px = DELTA_LABEL_GAP_PT / 72.0 * fig.dpi
    new_x1 = x1
    for t in left_aligned:
        w_px = t.get_window_extent(renderer).width
        need = x0 + (t.xy[0] - x0) * p_ax / (p_ax - gap_px - w_px - margin_px)
        new_x1 = max(new_x1, need)
    if new_x1 > x1:
        ax.set_xlim(x0, new_x1)
        ax.set_xticks(ticks)


# ============================================================
# PANEL B
# ============================================================

def add_title(ax, text, color):
    ax.text(0.5, 1.015, text, transform=ax.transAxes, ha="center", va="bottom",
            fontproperties=TITLE_FONT, color=color, zorder=10)


def plot_dos(ax, dos, o_color, title, show_ylabel):
    """Total + O-projected DOS; the occupied part under the O DOS is filled."""
    max_dos = 0.0
    handles = []
    for kind in ("total", "O"):
        E, D = dos[kind]
        max_dos = max(max_dos, float(np.max(D)))
        style = dict(DOS_STYLE[kind])
        if kind == "O":
            style["color"] = o_color
            ax.fill_betweenx(E, 0.0, D, where=E <= 0.0, interpolate=True, color=o_color,
                             alpha=SHADE_VALENCE_ALPHA, linewidth=0, zorder=1)
        h, = ax.plot(D, E, zorder=4 if kind == "total" else 3, **style)
        handles.append(h)
    ax.axhline(0.0, **FERMI_LINE_STYLE, zorder=2)
    ax.set_ylim(ELEC_EMIN, ELEC_EMAX)
    xmax = 1.05 * max_dos
    ax.set_xlim(-DOS_XPAD_FRACTION * xmax, xmax)
    ax.tick_params(axis="x", labelbottom=False)
    if show_ylabel:
        ax.set_ylabel(r"$E-\mu$ (eV)")
    else:
        ax.tick_params(axis="y", labelleft=False)
    ax.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.96, 0.67), fontsize=5.8,
              handlelength=1.25, handletextpad=0.45, labelspacing=0.20, borderaxespad=0.25)
    add_title(ax, title, o_color)
    ax.minorticks_on()


def label_top_y(fig, ax):
    """Figure y of the top of ax's x label."""
    renderer = fig.canvas.get_renderer()
    ax.get_tightbbox(renderer)            # lays out the x label
    y_px = ax.xaxis.label.get_window_extent(renderer).y1
    return fig.transFigure.inverted().transform((0.0, y_px))[1]


def add_shared_dos_labels(fig, ax_left, ax_right, ax_ref):
    """'DOS (a.u.)' under both DOS panels (level with ax_ref's x label) and
    '500 GPa' between the two titles."""
    left, right = ax_left.get_position(), ax_right.get_position()
    fig.text(0.5 * (left.x0 + right.x1), label_top_y(fig, ax_ref), "DOS (a.u.)",
             ha="center", va="top", fontsize=plt.rcParams["axes.labelsize"])
    fig.text(0.5 * (left.x1 + right.x0), left.y1 + 0.015 * left.height, "500 GPa",
             ha="center", va="bottom", fontsize=plt.rcParams["axes.labelsize"], color="#111111")


# ============================================================
# PANEL C
# ============================================================

def plot_state_renders(axs):
    images = []
    for ax, path in zip(axs, STATE_IMGS):
        images.append(ax.imshow(mpimg.imread(path), interpolation="lanczos"))
        ax.set_anchor("C")
        ax.set_axis_off()
    add_title(axs[0], STATE_TITLE, "#111111")
    return images


def add_state_xlabel(fig, ax_state, ax_ref):
    """Two-colour label centred under panel c, level with ax_ref's x label."""
    renderer = fig.canvas.get_renderer()
    fs = plt.rcParams["axes.labelsize"]
    y = label_top_y(fig, ax_ref)
    inv = fig.transFigure.inverted()
    # baseline that puts the regular text's top at y (as for "DOS (a.u.)")
    probe = fig.text(0, y, "DOS (a.u.)", va="top", fontsize=fs)
    probe_base = fig.text(0, y, "DOS (a.u.)", va="baseline", fontsize=fs)
    top_px = probe.get_window_extent(renderer).y1
    top_base_px = probe_base.get_window_extent(renderer).y1
    probe.remove()
    probe_base.remove()
    y_base = y - (inv.transform((0, top_base_px))[1] - inv.transform((0, top_px))[1])

    def font_kw(bold):
        return dict(fontproperties=TITLE_FONT) if bold else dict(fontsize=fs)

    def width(text, bold=False):
        t = fig.text(0, 0, text, **font_kw(bold))
        bb = t.get_window_extent(renderer)
        t.remove()
        return inv.transform((bb.x1, 0))[0] - inv.transform((bb.x0, 0))[0]

    space = width("a a") - width("aa")
    widths = [width(txt, bold) for txt, _, bold in STATE_XLABEL_PARTS]
    total = sum(widths) + space * (len(STATE_XLABEL_PARTS) - 1)
    pos = ax_state.get_position()
    x = 0.5 * (pos.x0 + pos.x1) - 0.5 * total
    for (txt, col, bold), w in zip(STATE_XLABEL_PARTS, widths):
        fig.text(x, y_base, txt, ha="left", va="baseline", color=col, **font_kw(bold))
        x += w + space


def add_panel_labels(fig, axes_and_labels):
    for label, ax in axes_and_labels:
        bbox = ax.get_position()
        fig.text(bbox.x0, bbox.y1 + 0.008, label, ha="left", va="bottom",
                 fontproperties=PANEL_LABEL_FONT, color="#111111")


# ============================================================
# MAIN
# ============================================================

def main():
    for path in STATE_IMGS:
        if not path.exists():
            raise SystemExit(f"{path.relative_to(HERE)} is missing: run ./render_all.sh first.")
    implicit = json.loads(IMPLICIT_DATA.read_text())

    fig = plt.figure(figsize=(FIG_W_CM * CM, FIG_H_CM * CM))
    ax_gap, ax_dos, ax_dos_explicit, ax_states = make_axes(fig)

    plot_gap(ax_gap, implicit)
    plot_dos(ax_dos, load_implicit_dos(implicit), IMPLICIT_COLOR, "Implicit", True)
    plot_dos(ax_dos_explicit, load_explicit_dos(EXPLICIT_DOS_FILE), EXPLICIT_COLOR,
             "Explicit", False)
    images = plot_state_renders(ax_states)
    add_panel_labels(fig, [("a", ax_gap), ("b", ax_dos), ("c", ax_states[0])])
    add_shared_dos_labels(fig, ax_dos, ax_dos_explicit, ax_gap)
    add_state_xlabel(fig, ax_states[1], ax_gap)

    fig.savefig(OUT.with_suffix(".png"), dpi=OUT_DPI)
    # PDF: embed the renders unresampled (full resolution) instead of
    # resampling them to the figure dpi
    for im in images:
        im.set_interpolation("none")
    fig.savefig(OUT.with_suffix(".pdf"))
    print(f"[DONE] Saved {OUT.with_suffix('.pdf')} and {OUT.with_suffix('.png')}")


if __name__ == "__main__":
    main()
