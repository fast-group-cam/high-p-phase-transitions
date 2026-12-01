#!/usr/bin/env bash
# Render all VMD images for Fig. 1 (atomistic + schematic views of every
# phase listed in fig1_config.json) into renders/.
#
# Usage:
#   ./render_all.sh                 # all phases
#   ./render_all.sh f-Sq a-Ch-BI    # selected phases
#
# The VMD executable is taken from $VMD, else `vmd` on the PATH, else the
# default macOS application bundle. ImageMagick (magick or convert) must be
# on the PATH.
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

if [[ $# -gt 0 ]]; then
    PHASES=("$@")
else
    # Phase names in figure order, read from the config.
    PHASES=($(python3 -c 'import json; print(" ".join(p["name"] for p in json.load(open("fig1_config.json"))["phases"]))'))
fi

mkdir -p renders/logs
for phase in "${PHASES[@]}"; do
    for kind in atomistic schematic; do
        log="renders/logs/${kind}_${phase}.log"
        echo "[${kind}] ${phase}"
        # The script is fed on stdin: with -e, VMD quits as soon as stdin
        # hits end-of-file, which can abort the script and leave blank images.
        if ! "${VMD}" -dispdev text -eofexit -args "${phase}" <"render_${kind}.tcl" >"${log}" 2>&1 \
            || ! grep -q '^FINISHED' "${log}"; then
            echo "  failed, see ${log}" >&2
            grep -A5 '^ERROR:' "${log}" >&2 || tail -n 20 "${log}" >&2
            exit 1
        fi
        grep -E '^(Wrote|  [0-9]+ )' "${log}" | sed 's/^/  /' || true
    done
done
echo "Done. Now run: python make_fig1.py"
