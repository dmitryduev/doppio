#!/bin/sh
# Redraw the terminal pictures of this directory from real runs:
#
#   cargo build --release -p doppio-cli && python3 tools/n24l2.py ../raw
#   EG069F=eg069f_1_1.IDI BLLAC=2200+420.u.2019_06_13.uvf docs/shots/render.sh ../raw
#
# RAW holds the N24L2 excerpts as tools/n24l2.py leaves them (346 MB). The store must have what the scan
# needs (`doppio data fetch ../raw/n24l2.vix`); nothing is fetched here. EG069F is eg069f_1_1.IDI of the
# EVN archive (944 MB, https://doi.org/10.48717/4796-nx26) and BLLAC the calibrated BL Lac visibilities
# of the MOJAVE survey (1.2 MB); neither is in the repository. A picture whose data are not given is left
# as it is, so `docs/shots/render.sh` alone redraws the one that needs only the repository
# (phaseref-linear.svg). Pictures are drawn by tools/term_svg.py, in the grid and colors of
# `crema --export-svg`. Commands run in a scratch directory with short file names, so that neither the
# titles nor the output carry a path of this machine.
set -eu
file() { echo "$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; }
raw=${1:+$(cd "$1" && pwd)}
eg069f=${EG069F:+$(file "$EG069F")}
bllac=${BLLAC:+$(file "$BLLAC")}
repo=$(cd "$(dirname "$0")/../.." && pwd)
out=$repo/docs/shots
PATH=${DOPPIO_BIN:-$repo/target/release}:$PATH
export PATH DOPPIO_OFFLINE=1
work=$(mktemp -d)
cd "$work"
shot() { name=$1; shift; python3 "$repo/tools/term_svg.py" "$out/$name.svg" "$@"; }

if [ -n "$raw" ]; then
    ln -s "$raw/n24l2.vix" n24l2.vix
    ln -s "$raw/n24l2_cm_no0004.vdif" cm.vdif
    ln -s "$raw/n24l2_de_no0004.vdif" de.vdif
    shot fx-live --size 110x40 \
        --title '$ doppio fx n24l2.vix --scan No0004 --start 2024-05-23T12:41:47 --input Cm=cm.vdif --input De=de.vdif \' \
        --title '      --zero-clock --channel CH02 --band outer --seconds 2 --live --events ll-outer.jsonl -o ll-outer.json' \
        -- doppio fx n24l2.vix --scan No0004 --start 2024-05-23T12:41:47 --input Cm=cm.vdif --input De=de.vdif \
        --zero-clock --channel CH02 --band outer --seconds 2 --live --events ll-outer.jsonl -o ll-outer.json

    # The browser monitor of the same run, for docs/benchmarks/affogato-monitor-ui.png: open it, or
    #   chrome --headless=new --force-device-scale-factor=2 --window-size=1050,690 --screenshot=OUT.png file://$work/monitor.html
    python3 "$repo/tools/affogato.py" ll-outer.jsonl --html monitor.html
    echo "fx-live.svg in $out, the browser monitor in $work/monitor.html"
fi

ln -s "$repo/crates/doppio-py/tests/fixtures/linear.fits" linear.fits
shot phaseref-linear --size 124x50 --wrap \
    --title '$ doppio phaseref linear.fits --calibrator CAL --target TARGET --check CHECK --combine all -q' \
    -- doppio phaseref linear.fits --calibrator CAL --target TARGET --check CHECK --combine all -q

if [ -n "$eg069f" ]; then
    ln -s "$eg069f" eg069f.IDI
    shot phaseref-eg069f --size 124x50 --wrap \
        --title '$ doppio phaseref eg069f.IDI --calibrator J1818+5017 --target AMHER --check J1809+5007 \' \
        --title '      --check-position 18:09:15.0691825 +50:07:28.20155 --combine all --mount YS=nasmyth-right -q' \
        -- doppio phaseref eg069f.IDI --calibrator J1818+5017 --target AMHER --check J1809+5007 \
        --check-position 18:09:15.0691825 +50:07:28.20155 --combine all --mount YS=nasmyth-right -q
fi

if [ -n "$bllac" ]; then
    ln -s "$bllac" 2200+420.uvf
    shot image-position --size 124x50 --wrap \
        --title '$ doppio image 2200+420.uvf --npix 1024 --cell 0.1 -q && doppio position 2200+420.uvf -q' \
        -- sh -c 'doppio image 2200+420.uvf --npix 1024 --cell 0.1 -q && echo && doppio position 2200+420.uvf -q'
fi

if grep -lE '/(Users|home|private|tmp)/' "$out"/*.svg; then
    echo "a picture names a path of this machine" >&2
    exit 1
fi
