# Figure 1 – Phase sequence under lateral pressure

Each panel shows one phase of confined water. The lower-left triangle shows
the **schematic** oxygen network, the upper-right triangle the
**atom-resolved** top view (O + H), and the strip below it an atom-resolved
side view. Both halves of a panel are rendered from the same structure.

## Structures

The structures shown in the figure are in [`structures/`](structures)
(extended XYZ). Each one is taken at the lateral pressure P∥ listed below.

| Panel     | File                       | Lateral pressure P∥ |
|-----------|----------------------------|---------------------|
| f-Sq      | `structures/f-Sq.xyz`      | 10 bar              |
| f-Rh      | `structures/f-Rh.xyz`      | 10 bar              |
| b-ZZ-qBI  | `structures/b-ZZ-qBI.xyz`  | 50 GPa              |
| c-fSq-BI  | `structures/c-fSq-BI.xyz`  | 100 GPa             |
| a-Rh-BI   | `structures/a-Rh-BI.xyz`   | 350 GPa             |
| a-Ch-BI   | `structures/a-Ch-BI.xyz`   | 400 GPa             |

## Reproducing the figure

Requirements:

- [VMD](https://www.ks.uiuc.edu/Research/vmd/) 1.9.3 or newer (uses its
  built-in Tachyon renderer and Tcl `json` package),
- [ImageMagick](https://imagemagick.org) (`magick` or `convert`) to convert
  the Tachyon output to PNG and PDF,
- Python => 3.9 with `numpy`, `matplotlib` and `pillow`.

From this folder:

```bash
./render_all.sh        # 1. VMD: atomistic + schematic renders -> renders/
python make_fig1.py    # 2. assemble the figure -> Fig1.pdf (+ Fig1.png)
```

Both steps regenerate them in about a minute.

`render_all.sh` finds VMD via `$VMD`, then `vmd` on the `PATH`, then the
default macOS app bundle (`/Applications/VMD*.app`). To use a specific
binary: `VMD=/path/to/vmd ./render_all.sh`. Single phases can be
re-rendered with e.g. `./render_all.sh a-Ch-BI`.

The individual VMD scripts can also be run by hand (from this folder):

```bash
vmd -dispdev text -eofexit -args f-Sq < render_atomistic.tcl
vmd -dispdev text -eofexit -args f-Sq < render_schematic.tcl
```

The scripts are fed on standard input on purpose: with `-e script.tcl`,
VMD quits as soon as its standard input reaches end-of-file, which can cut
the script short and leave blank images when it is not run from an
interactive terminal.

## Outputs

- `renders/atomistic/<phase>_top.{png,pdf}`, `<phase>_side.{png,pdf}` and
  `renders/schematic/<phase>.{png,pdf}`: the VMD renders, each as PNG and
  as a single-page PDF holding the same pixels (lossless). A `.json`
  side-car records the scale (px/A) and extent (A) of every render.
- `Fig1.pdf`: the final figure. Text, frames, brackets and the arrow are
  vector graphics. The renders are embedded at their full native
  resolution (about 1400 dpi at print size), not resampled.
- `Fig1.png`: 600 dpi raster version for quick viewing.

## Files

| File                    | Purpose |
|-------------------------|---------|
| `fig1_config.json`      | Contains phase order, structure files, labels, pressure ranges, frame colours, crop windows and all per-phase rendering parameters. Read by both the VMD scripts and `make_fig1.py`. |
| `structures/`           | The six structures shown in the figure. |
| `render_atomistic.tcl`  | VMD: top and side views with O (dark red = lower sheet, blue = upper sheet), H, covalent O–H bonds and dashed hydrogen bonds. |
| `render_schematic.tcl`  | VMD: schematic oxygen network (vertices = O; edges from O–O distances, `"mode": "oo"`, or from O–H–O bridges, `"mode": "bridge"`). |
| `vmd_common.tcl`        | Shared Tcl helpers: extended-XYZ reader, in-plane rotation, periodic replication, fixed-scale view, rendering. |
| `render_all.sh`         | Runs both VMD scripts for every phase; logs go to `renders/logs/`. |
| `make_fig1.py`          | Crops the renders and assembles the figure. |

## How the pieces fit together

- **Fixed physical scale.** The VMD scripts do not use VMD's automatic
  zoom. They set the view matrices so that one Ångström spans exactly
  `px_per_ang` pixels and the window centre (the O centroid of the unit cell
  plus `centre_offset`) sits at the image centre. Every crop in
  `make_fig1.py` is therefore defined in Ångström. Atoms have the same size
  in all panels, and each panel shows the same area (`top_window`).
- **Same orientation in both halves.** `rotation_deg` rotates the
  structure in the plane before either view is rendered, so the schematic
  and the atomistic triangle of a panel line up.
- **Clean edges.** The renders include a `margin` around the window.
  `make_fig1.py` shifts each crop by at most this margin so that the visible
  edges (top and right edges of the top view; left and right edges of the
  side strip) cut through as few atoms as possible.
- **Hydrogen bonds.** Each H gets a dashed bond to its nearest non-covalent
  O within `hbond_cutoff`. With
  `"hbond_same_layer": true` only acceptors in the donor's own sheet count,
  so the sheets of a bilayer are not connected. `"same_layer_only": true`
  does the same for the O–H–O bridges of a `"bridge"` schematic.
- **Side views.** `side_view` is the viewing direction (`along_y`: the
  strip shows x horizontally; `along_x`: y horizontally). `side_depth`
  limits the side view to a slab of that thickness. This is useful for
  oblique cells, where projecting the whole patch smears the rows; H atoms
  are kept with their nearest O.
