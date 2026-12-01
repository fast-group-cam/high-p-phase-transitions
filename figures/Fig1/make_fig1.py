"""
Fig. 1: phase sequence of confined water with increasing lateral pressure.

Every phase gets one panel. Its lower-left triangle shows the schematic
oxygen network, its upper-right triangle the atom-resolved top view (O + H),
and a strip below the panel shows an atom-resolved side view.

Inputs (all produced by ./render_all.sh from the structures in
../../ice-structures, see README.md):
    renders/schematic/<phase>.png
    renders/atomistic/<phase>_top.png  (+ .json with the scale in px/A)
    renders/atomistic/<phase>_side.png (+ .json)
Phase list, colours, labels and window sizes come from fig1_config.json.

All atomistic crops are defined in Angstrom, so atoms have the same size in
every panel and each panel shows the same area of the structure. Each
window is shifted by at most `margin` (fig1_config.json) so that its
visible edges cut through as few atoms as possible.

Usage:
    python make_fig1.py                       # writes Fig1.png and Fig1.pdf
    python make_fig1.py --output-dir out --stem Fig1_test
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Ellipse, PathPatch, Polygon, Rectangle
from matplotlib.path import Path as MplPath
from PIL import Image

HERE = Path(__file__).resolve().parent
Image.MAX_IMAGE_PIXELS = None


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
CAPTION_FONT = _font(8.0, bold=False)
RANGE_FONT = _font(8.0, bold=True)
AXIS_LABEL_FONT = _font(9.0, bold=True)

# ---------------------------------------------------------------------------
# Figure geometry
# ---------------------------------------------------------------------------

CM = 1.0 / 2.54
FIG_W_CM = 18.0
FIG_H_CM = 9.3

PANEL_LEFT = 0.020
PANEL_RIGHT = 0.985
PANEL_GAP = 0.016

# Vertical layout (cm, stored as figure fractions): top-view panel above a
# side-view strip.
TOP_BOTTOM = 4.00 / FIG_H_CM
STRIP_GAP = 0.12 / FIG_H_CM
LABEL_PAD = 0.36 / FIG_H_CM  # phase name above the top view

# Molecular / atomic header above the phase names (cm above the top views).
BRACKET_PAD_CM = 0.72
BRACKET_TICK_CM = 0.14
BRACKET_LW = 1.6
HEADER_PAD_CM = 1.10
HEADER_GAP_CM = 0.22  # between heading, icon and caption

# Header text and icon per "group" value in fig1_config.json.
HEADERS = {
    "molecular": ("Molecular", "intact", r"intact H$_\mathregular{2}$O"),
    "atomic": ("Atomic", "symmetric", "symmetric O–H–O"),
}

O_COLORS = ("#5c0000", "#c41a1a", "#ff9a9a")  # edge, body, highlight
H_COLORS = ("#9a9a9a", "#e8e8e8", "#ffffff")
O_RADIUS_CM = 0.105
H_RADIUS_CM = 0.060
ICON_BOND_LW = 2.4

PANEL_BORDER_LW = 2.6
SPLIT_LINE_LW = 2.6
PANEL_BORDER_COLOR = "#111111"

RANGE_Y = 2.16 / FIG_H_CM

ARROW_X = 0.030
ARROW_Y = 1.40 / FIG_H_CM
ARROW_DX = 0.940
ARROW_LINEWIDTH = 3.0
ARROW_HEAD_WIDTH = 0.40 / FIG_H_CM
ARROW_HEAD_LENGTH = 0.020
ARROW_COLOR = "#202020"
ARROW_LABEL_Y = 0.80 / FIG_H_CM

OUTPUT_DPI = 600

# Resolution of the coarse "ink" map used to place the crop windows.
INK_PX_PER_ANG = 20

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.size": 7.2,
    }
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--config", type=Path, default=HERE / "fig1_config.json")
    parser.add_argument("--renders", type=Path, default=HERE / "renders")
    parser.add_argument("--output-dir", type=Path, default=HERE)
    parser.add_argument("--stem", default="Fig1", help="Output name without extension.")
    return parser.parse_args()


# ---------------------------------------------------------------------------
# Image handling
# ---------------------------------------------------------------------------


def flatten_on_white(img: Image.Image) -> Image.Image:
    """Composite an RGBA image on white (transparent areas would turn black)."""
    img = img.convert("RGBA")
    background = Image.new("RGBA", img.size, (255, 255, 255, 255))
    return Image.alpha_composite(background, img).convert("RGB")


def crop_to_aspect(img: Image.Image, target_aspect: float) -> Image.Image:
    """Centre-crop an image to a target width / height ratio."""
    width, height = img.size
    aspect = width / height
    if abs(aspect - target_aspect) < 1.0e-3:
        return img
    if aspect > target_aspect:
        new_width = round(height * target_aspect)
        left = (width - new_width) // 2
        return img.crop((left, 0, left + new_width, height))
    new_height = round(width / target_aspect)
    top = (height - new_height) // 2
    return img.crop((0, top, width, top + new_height))


def load_render(path: Path) -> tuple[Image.Image, dict]:
    """A VMD render and its side-car JSON (scale and extent in Angstrom)."""
    meta_path = path.with_suffix(".json")
    for p in (path, meta_path):
        if not p.exists():
            raise FileNotFoundError(f"{p} is missing - run ./render_all.sh first.")
    img = flatten_on_white(Image.open(path))
    meta = json.loads(meta_path.read_text())
    expected = (
        round(meta["width_ang"] * meta["px_per_ang"]),
        round(meta["height_ang"] * meta["px_per_ang"]),
    )
    if img.size != expected:
        raise ValueError(f"{path}: size {img.size} does not match its JSON {expected}.")
    return img, meta


def ink_map(img: Image.Image, px_per_ang: float) -> np.ndarray:
    """Coarse map of drawn (non-white) pixels at INK_PX_PER_ANG."""
    scale = INK_PX_PER_ANG / px_per_ang
    size = (max(1, round(img.width * scale)), max(1, round(img.height * scale)))
    gray = np.asarray(img.convert("L").resize(size, Image.BILINEAR))
    return gray < 200


def snap_window(
    ink: np.ndarray,
    x0: float,
    y0: float,
    width: float,
    height: float,
    edges: tuple[str, ...],
    max_shift: float,
) -> tuple[float, float]:
    """Shift a window (Angstrom, from the top-left image corner) by up to
    max_shift so that the given edges cut through as little ink as possible.

    edges is a subset of ("top", "bottom", "left", "right"). The window stays
    inside the image. Ties are broken towards the requested position.
    """
    s = INK_PX_PER_ANG
    h, w = ink.shape
    win_w, win_h = round(width * s), round(height * s)
    steps = range(-round(max_shift * s), round(max_shift * s) + 1)
    move_y = any(e in edges for e in ("top", "bottom"))
    move_x = any(e in edges for e in ("left", "right"))

    best = None
    for dy in steps if move_y else (0,):
        for dx in steps if move_x else (0,):
            left = round(x0 * s) + dx
            top = round(y0 * s) + dy
            if left < 0 or top < 0 or left + win_w > w or top + win_h > h:
                continue
            cost = 0
            if "top" in edges:
                cost += ink[top, left : left + win_w].sum()
            if "bottom" in edges:
                cost += ink[top + win_h - 1, left : left + win_w].sum()
            if "left" in edges:
                cost += ink[top : top + win_h, left].sum()
            if "right" in edges:
                cost += ink[top : top + win_h, left + win_w - 1].sum()
            key = (cost, dx * dx + dy * dy)
            if best is None or key < best[0]:
                best = (key, left, top)

    if best is None:
        return x0, y0
    return best[1] / s, best[2] / s


def crop_ang(img: Image.Image, px_per_ang: float, x0, y0, width, height) -> Image.Image:
    box = tuple(round(v * px_per_ang) for v in (x0, y0, x0 + width, y0 + height))
    return img.crop(box)


def atomistic_views(renders: Path, name: str, cfg: dict) -> tuple[Image.Image, Image.Image]:
    """Top-view window and side-view strip of one phase."""
    win_w, win_h = cfg["atomistic"]["top_window"]
    margin = cfg["atomistic"]["margin"]

    top_img, top_meta = load_render(renders / "atomistic" / f"{name}_top.png")
    ppa = top_meta["px_per_ang"]
    # Only the top and right edges of the top view are visible; the left and
    # bottom edges lie under the schematic triangle.
    x0 = 0.5 * (top_meta["width_ang"] - win_w)
    y0 = 0.5 * (top_meta["height_ang"] - win_h)
    tx, ty = snap_window(
        ink_map(top_img, ppa), x0, y0, win_w, win_h, ("top", "right"), margin
    )
    top_view = crop_ang(top_img, ppa, tx, ty, win_w, win_h)

    side_img, side_meta = load_render(renders / "atomistic" / f"{name}_side.png")
    sppa = side_meta["px_per_ang"]
    sx0 = 0.5 * (side_meta["width_ang"] - win_w)
    sx, _ = snap_window(
        ink_map(side_img, sppa), sx0, 0.0, win_w, side_meta["height_ang"],
        ("left", "right"), margin,
    )
    strip = crop_ang(side_img, sppa, sx, 0.0, win_w, side_meta["height_ang"])
    print(
        f"  {name}: top window shifted by ({tx - x0:+.2f}, {ty - y0:+.2f}) A, "
        f"side window by {sx - sx0:+.2f} A"
    )
    return top_view, strip


# ---------------------------------------------------------------------------
# Drawing
# ---------------------------------------------------------------------------


def diagonal_clip(*, upper_right: bool, transform) -> PathPatch:
    """Triangular clip path for a top-left to bottom-right split."""
    if upper_right:
        vertices = [(0.0, 1.0), (1.0, 1.0), (1.0, 0.0), (0.0, 1.0)]
    else:
        vertices = [(0.0, 1.0), (1.0, 0.0), (0.0, 0.0), (0.0, 1.0)]
    return PathPatch(MplPath(vertices), transform=transform, facecolor="none")


def new_panel_axes(fig: plt.Figure, bounds) -> plt.Axes:
    ax = fig.add_axes(bounds)
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_facecolor("white")
    for spine in ax.spines.values():
        spine.set_visible(False)
    return ax


def add_frame(ax: plt.Axes, color: str) -> None:
    ax.add_patch(
        Rectangle(
            (0.0, 0.0), 1.0, 1.0,
            fill=False, edgecolor=color, linewidth=PANEL_BORDER_LW,
            joinstyle="miter", transform=ax.transAxes, clip_on=False, zorder=5,
        )
    )


def show(ax: plt.Axes, img: Image.Image):
    return ax.imshow(
        img, extent=(0.0, 1.0, 0.0, 1.0), interpolation="lanczos", aspect="auto", zorder=1
    )


def draw_phase(fig, *, top_bounds, side_bounds, schematic, top_view, strip, color) -> list:
    """Split top-view panel and side-view strip of one phase; returns the
    image artists."""
    _, _, width, height = top_bounds
    top_aspect = (FIG_W_CM * width) / (FIG_H_CM * height)

    top_ax = new_panel_axes(fig, top_bounds)
    lower = show(top_ax, crop_to_aspect(schematic, top_aspect))
    lower.set_clip_path(diagonal_clip(upper_right=False, transform=top_ax.transAxes))
    upper = show(top_ax, top_view)
    upper.set_clip_path(diagonal_clip(upper_right=True, transform=top_ax.transAxes))

    top_ax.plot(
        [0.0, 1.0], [1.0, 0.0],
        color=PANEL_BORDER_COLOR, linewidth=SPLIT_LINE_LW, solid_capstyle="butt",
        transform=top_ax.transAxes, clip_on=False, zorder=4,
    )
    add_frame(top_ax, color)

    side_ax = new_panel_axes(fig, side_bounds)
    side = show(side_ax, strip)
    add_frame(side_ax, color)
    return [lower, upper, side]


def cm_to_fig(x_cm: float, y_cm: float) -> tuple[float, float]:
    return x_cm / FIG_W_CM, y_cm / FIG_H_CM


def draw_sphere(canvas, x_cm, y_cm, r_cm, colors) -> None:
    """Shaded ball, lit from the upper left like the renders."""
    edge, body, highlight = (np.array(matplotlib.colors.to_rgb(c)) for c in colors)
    n_rings = 14
    for i in range(n_rings):
        t = i / (n_rings - 1)  # 0: outer rim, 1: highlight spot
        radius = r_cm * (1.0 - 0.82 * t)
        shift = 0.32 * r_cm * t
        if t < 0.5:
            color = edge + (body - edge) * (t / 0.5)
        else:
            color = body + (highlight - body) * ((t - 0.5) / 0.5)
        cx, cy = cm_to_fig(x_cm - shift, y_cm + shift)
        canvas.add_patch(
            Ellipse(
                (cx, cy), 2.0 * radius / FIG_W_CM, 2.0 * radius / FIG_H_CM,
                facecolor=color, edgecolor="none", transform=canvas.transAxes,
                zorder=4 + 0.01 * i,
            )
        )


def draw_icon(canvas, kind: str, x_cm: float, y_cm: float) -> float:
    """O-H-O motif starting at x_cm; returns its width in cm.

    "intact": covalent O-H bond plus a dotted hydrogen bond to the next O.
    "symmetric": H centred between both O with two equal bonds.
    """
    if kind == "intact":
        xs = (O_RADIUS_CM, O_RADIUS_CM + 0.24, O_RADIUS_CM + 0.68)
        styles = ("-", (0, (1.0, 1.1)))
        widths = (ICON_BOND_LW, 1.3)
    else:
        xs = (O_RADIUS_CM, O_RADIUS_CM + 0.34, O_RADIUS_CM + 0.68)
        styles = ("-", "-")
        widths = (ICON_BOND_LW, ICON_BOND_LW)

    for (xa, xb), style, lw in zip(((xs[0], xs[1]), (xs[1], xs[2])), styles, widths):
        canvas.plot(
            [(x_cm + xa) / FIG_W_CM, (x_cm + xb) / FIG_W_CM], [y_cm / FIG_H_CM] * 2,
            color="#111111", linewidth=lw, linestyle=style, solid_capstyle="butt",
            transform=canvas.transAxes, zorder=3,
        )
    draw_sphere(canvas, x_cm + xs[0], y_cm, O_RADIUS_CM, O_COLORS)
    draw_sphere(canvas, x_cm + xs[2], y_cm, O_RADIUS_CM, O_COLORS)
    draw_sphere(canvas, x_cm + xs[1], y_cm, H_RADIUS_CM, H_COLORS)
    return xs[2] + O_RADIUS_CM


def text_width_cm(fig, text: str, font: FontProperties) -> float:
    artist = fig.text(0.0, 0.0, text, fontproperties=font)
    width_px = artist.get_window_extent(fig.canvas.get_renderer()).width
    artist.remove()
    return width_px / fig.dpi * 2.54


def header_groups(phases: list[dict]) -> list[tuple[str, int, int]]:
    """Runs of consecutive phases with the same "group": (group, first, last)."""
    groups = []
    for i, phase in enumerate(phases):
        if groups and groups[-1][0] == phase["group"]:
            groups[-1][2] = i
        else:
            groups.append([phase["group"], i, i])
    return [tuple(g) for g in groups]


def draw_header(fig, canvas, *, phases, lefts, panel_width, top_cm) -> None:
    """Brackets over the molecular and atomic phases with heading and icon."""
    bracket_y = top_cm + BRACKET_PAD_CM
    header_y = top_cm + HEADER_PAD_CM
    icon_width = 2 * O_RADIUS_CM + 0.68

    for group, first, last in header_groups(phases):
        heading, icon, caption = HEADERS[group]
        x0 = lefts[first] * FIG_W_CM
        x1 = (lefts[last] + panel_width) * FIG_W_CM
        canvas.plot(
            [x0 / FIG_W_CM, x0 / FIG_W_CM, x1 / FIG_W_CM, x1 / FIG_W_CM],
            [
                (bracket_y - BRACKET_TICK_CM) / FIG_H_CM,
                bracket_y / FIG_H_CM,
                bracket_y / FIG_H_CM,
                (bracket_y - BRACKET_TICK_CM) / FIG_H_CM,
            ],
            color=PANEL_BORDER_COLOR, linewidth=BRACKET_LW, solid_joinstyle="miter",
            transform=canvas.transAxes, clip_on=False,
        )

        # Centre "heading  icon  caption" over the bracket.
        w_head = text_width_cm(fig, heading, HEADER_FONT)
        w_cap = text_width_cm(fig, caption, CAPTION_FONT)
        total = w_head + HEADER_GAP_CM + icon_width + HEADER_GAP_CM + w_cap
        x = 0.5 * (x0 + x1) - 0.5 * total

        canvas.text(
            x / FIG_W_CM, header_y / FIG_H_CM, heading, ha="left",
            va="center_baseline", fontproperties=HEADER_FONT, color="#111111",
        )
        x += w_head + HEADER_GAP_CM
        x += draw_icon(canvas, icon, x, header_y + 0.02) + HEADER_GAP_CM
        canvas.text(
            x / FIG_W_CM, header_y / FIG_H_CM, caption, ha="left",
            va="center_baseline", fontproperties=CAPTION_FONT, color="#111111",
        )


def draw_pressure_arrow(canvas) -> None:
    shaft_end_x = ARROW_X + ARROW_DX - ARROW_HEAD_LENGTH
    canvas.plot(
        [ARROW_X, shaft_end_x], [ARROW_Y, ARROW_Y],
        color=ARROW_COLOR, linewidth=ARROW_LINEWIDTH, solid_capstyle="round",
        transform=canvas.transAxes, clip_on=False, zorder=2,
    )
    canvas.add_patch(
        Polygon(
            [
                (shaft_end_x - 0.004, ARROW_Y - ARROW_HEAD_WIDTH / 2.0),
                (ARROW_X + ARROW_DX, ARROW_Y),
                (shaft_end_x - 0.004, ARROW_Y + ARROW_HEAD_WIDTH / 2.0),
            ],
            closed=True, facecolor=ARROW_COLOR, edgecolor=ARROW_COLOR, linewidth=0.0,
            transform=canvas.transAxes, clip_on=False, zorder=3,
        )
    )
    canvas.text(
        0.5, ARROW_LABEL_Y, r"Lateral pressure $\mathbf{P_{\parallel}}$",
        ha="center", va="center", fontproperties=AXIS_LABEL_FONT, color="#111111",
    )


def main() -> None:
    args = parse_args()
    cfg = json.loads(args.config.read_text(encoding="utf-8"))
    phases = cfg["phases"]
    win_w, win_h = cfg["atomistic"]["top_window"]
    side_h = cfg["atomistic"]["side_window_height"]
    args.output_dir.mkdir(parents=True, exist_ok=True)

    fig = plt.figure(figsize=(FIG_W_CM * CM, FIG_H_CM * CM), facecolor="white")
    canvas = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    canvas.set_xlim(0.0, 1.0)
    canvas.set_ylim(0.0, 1.0)
    canvas.axis("off")

    n = len(phases)
    panel_width = (PANEL_RIGHT - PANEL_LEFT - PANEL_GAP * (n - 1)) / n
    # Panels keep the aspect ratio of their crop windows, so atoms have the
    # same size in the top view and in the side strip.
    ang_height = panel_width * FIG_W_CM / FIG_H_CM / win_w  # 1 A in figure units
    top_height = win_h * ang_height
    side_height = side_h * ang_height
    side_bottom = TOP_BOTTOM - STRIP_GAP - side_height

    lefts = [PANEL_LEFT + i * (panel_width + PANEL_GAP) for i in range(n)]
    images = []
    for left, phase in zip(lefts, phases):
        name = phase["name"]
        schematic, _ = load_render(args.renders / "schematic" / f"{name}.png")
        top_view, strip = atomistic_views(args.renders, name, cfg)
        images += draw_phase(
            fig,
            top_bounds=(left, TOP_BOTTOM, panel_width, top_height),
            side_bounds=(left, side_bottom, panel_width, side_height),
            schematic=schematic,
            top_view=top_view,
            strip=strip,
            color=phase["frame_color"],
        )
        centre = left + panel_width / 2.0
        canvas.text(
            centre, TOP_BOTTOM + top_height + LABEL_PAD, name, ha="center",
            va="center", fontproperties=PANEL_LABEL_FONT, color=phase["frame_color"],
        )
        canvas.text(
            centre, RANGE_Y, phase["pressure_range"], ha="center", va="center",
            fontproperties=RANGE_FONT, color="#111111",
        )

    draw_header(
        fig, canvas, phases=phases, lefts=lefts, panel_width=panel_width,
        top_cm=(TOP_BOTTOM + top_height) * FIG_H_CM,
    )
    draw_pressure_arrow(canvas)

    # PNG: renders resampled (Lanczos) to OUTPUT_DPI.
    png = args.output_dir / f"{args.stem}.png"
    fig.savefig(png, dpi=OUTPUT_DPI, facecolor="white")
    print(f"[DONE] Saved {png}")

    # PDF: text, frames and arrow stay vector; with interpolation "none" the
    # renders are embedded unresampled at their full native resolution
    # (~1400 dpi at print size) instead of being resampled to OUTPUT_DPI.
    for im in images:
        im.set_interpolation("none")
    pdf = args.output_dir / f"{args.stem}.pdf"
    fig.savefig(pdf, dpi=OUTPUT_DPI, facecolor="white")
    print(f"[DONE] Saved {pdf}")
    plt.close(fig)


if __name__ == "__main__":
    main()
