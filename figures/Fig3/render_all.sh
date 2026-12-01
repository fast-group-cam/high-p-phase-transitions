#!/usr/bin/env bash
# Render panel a of Fig. 3 (side view of the diamond anvil cell and top view
# of the O lattice) into renders/side.{png,pdf} and renders/top.{png,pdf}.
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

# Settings used in the figure (same scale for both views)
export VIEW_SCALE=0.08 LATTICE_RADIUS=0.09
export O2_RGB="0.84 0.10 0.10" O1_RGB="0.96 0.60 0.56"            # upper / lower O layer
export LATTICE_RGB="0.55 0.05 0.05" LATTICE1_RGB="0.93 0.55 0.50"  # upper / lower lattice lines

mkdir -p renders
render() {  # <tag> <width> <height>
    local tag=$1 log="renders/$1.log"
    export TAG=$1 WIN_W=$2 WIN_H=$3
    echo "[render] ${tag}"
    # The script is fed on stdin: with -e, VMD quits as soon as stdin hits
    # end-of-file, which can abort the script and leave blank images.
    if ! "${VMD}" -dispdev text -eofexit <render_scene.tcl >"${log}" 2>&1 \
        || ! grep -q '^FINISHED' "${log}"; then
        echo "  failed, see ${log}" >&2
        grep -A5 '^ERROR' "${log}" >&2 || tail -n 20 "${log}" >&2
        exit 1
    fi
    "${IM}" "renders/${tag}.tga" -background white -alpha remove -alpha off \
        -fuzz 3% -trim +repage -bordercolor white -border 20 "renders/${tag}.png"
    rm -f "renders/${tag}.tga"
    # same pixels as a single-page PDF (lossless; 600 dpi only sets the page size)
    "${IM}" "renders/${tag}.png" -units PixelsPerInch -density 600 -compress Zip \
        "renders/${tag}.pdf"
    echo "  wrote renders/${tag}.png and renders/${tag}.pdf"
}

"${PYTHON}" make_scenes.py side side
render side 2400 2400

TOP_H_ATOMS=0 OH_BONDS=0 LATTICE=both TOP_H=9.7 OO_CUT=2.8 \
    "${PYTHON}" make_scenes.py top top
render top 2400 2400

echo "Done. Now run: python make_fig3.py"
