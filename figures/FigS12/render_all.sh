#!/usr/bin/env bash
# Render Fig. S12 (side view of the diamond anvil cell, 2 x 2 supercell)
# into FigS12.png and FigS12.pdf.
#
# The VMD executable is taken from $VMD, else `vmd` on the PATH, else the
# default macOS application bundle. Needs ImageMagick (magick or convert).
set -euo pipefail

cd "$(dirname "$0")"

# relaxed structure (FHI-aims), stored with the diamond-anvil workflow
GEOM=../../diamond_anvil/ice_structure/40_dos_intermediate/geometry.in
# render window in pixels; the image is trimmed to the structure afterwards
# (about 3x the resolution of the SI version)
WIDTH=2000
HEIGHT=5400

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
IM=$(command -v magick || command -v convert || true)
if [[ -z "${IM}" ]]; then
    echo "ImageMagick (magick or convert) not found." >&2
    exit 1
fi

mkdir -p renders
log=renders/FigS12.log
echo "[render] FigS12"
# The script is fed on stdin: with -e, VMD quits as soon as stdin hits
# end-of-file, which can abort the script and leave blank images.
if ! "${VMD}" -dispdev text -eofexit -args "${GEOM}" "${WIDTH}" "${HEIGHT}" \
        <render_figS12.tcl >"${log}" 2>&1 || ! grep -q '^FINISHED' "${log}"; then
    echo "  failed, see ${log}" >&2
    grep -A5 '^ERROR' "${log}" >&2 || tail -n 20 "${log}" >&2
    exit 1
fi
# white background; near-white AO haze (#d9d9d9 +-12 %) set to pure white;
# trimmed to the structure with a 20 px white border
"${IM}" renders/FigS12.tga -background white -alpha remove -alpha off \
    -fuzz 12% -fill white -opaque "#d9d9d9" \
    -fuzz 3% -trim +repage -bordercolor white -border 20 FigS12.png
rm -f renders/FigS12.tga
# same pixels as a single-page PDF (lossless; 600 dpi only sets the page size)
"${IM}" FigS12.png -units PixelsPerInch -density 600 -compress Zip FigS12.pdf
echo "Done: FigS12.png and FigS12.pdf"
