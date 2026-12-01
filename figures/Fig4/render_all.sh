#!/usr/bin/env bash
# Render panel c of Fig. 4 (Gamma-point VBM of the explicit cell: top view of
# the water layer, side view with the anvils) into renders/vbm_top.{png,pdf} and
# renders/vbm_side.{png,pdf}.
#
# The VMD executable is taken from $VMD, else `vmd` on the PATH, else the
# default macOS application bundle. Needs python3 with numpy + scipy and
# ImageMagick (magick or convert).
set -euo pipefail

cd "$(dirname "$0")"

if [[ -z "${VMD:-}" ]]; then
    if command -v vmd >/dev/null 2>&1; then
        VMD=vmd
    else
        VMD=$(ls -d /Applications/VMD*.app/Contents/vmd/vmd_MACOS* 2>/dev/null | head -n 1 || true)
    fi
fi
if [[ -z "${VMD}" ]]; then
    echo "VMD not found. Set VMD=/path/to/vmd and rerun." >&2
    exit 1
fi
PYTHON=${PYTHON:-python3}
IM=$(command -v magick || command -v convert || true)
if [[ -z "${IM}" ]]; then
    echo "ImageMagick (magick or convert) not found." >&2
    exit 1
fi

# Settings used in the figure: zoom and isosurface colour / opacity
export VIEW_SCALE=0.85 ISO_R=0.95 ISO_G=0.70 ISO_B=0.15 ISO_OPACITY=0.6

mkdir -p renders
render() {  # <tag> <width> <height>
    local tag=$1 log="renders/$1.log"
    echo "[render] ${tag}"
    # The script is fed on stdin: with -e, VMD quits as soon as stdin hits
    # end-of-file, which can abort the script and leave blank images.
    if ! "${VMD}" -dispdev text -eofexit -args "$1" "$2" "$3" <render_state.tcl >"${log}" 2>&1 \
        || ! grep -q '^FINISHED' "${log}"; then
        echo "  failed, see ${log}" >&2
        grep -A5 '^ERROR' "${log}" >&2 || tail -n 20 "${log}" >&2
        exit 1
    fi
    "${IM}" "renders/${tag}.tga" -fuzz 3% -trim +repage -bordercolor white -border 20 \
        "renders/${tag}.png"
    rm -f "renders/${tag}.tga"
    # same pixels as a single-page PDF (lossless; 600 dpi only sets the page size)
    "${IM}" "renders/${tag}.png" -units PixelsPerInch -density 600 -compress Zip \
        "renders/${tag}.pdf"
    echo "  wrote renders/${tag}.png and renders/${tag}.pdf"
}

# make_scene.py <z_lo> <z_hi> <tag> <y_frac> <top|side> <rot_z_deg>
"${PYTHON}" make_scene.py 6.9 17.8 vbm_side 1.0 side 35    # anvils + water, edge-on
render vbm_side 4400 4400
"${PYTHON}" make_scene.py 10.8 13.9 vbm_top 1.0 top 0      # water layer only, from above
render vbm_top 4400 4400

echo "Done. Now run: python make_fig4.py"
