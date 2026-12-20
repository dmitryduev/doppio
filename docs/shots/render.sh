#!/bin/sh
# Redraw the terminal pictures of this directory from real runs:
#
#   cargo build --release -p doppio-cli && python3 tools/n24l2.py ../raw
#   docs/shots/render.sh ../raw
#
# RAW holds the N24L2 excerpts as tools/n24l2.py leaves them (346 MB). The store must have what the scan
# needs (`doppio data fetch ../raw/n24l2.vix`); nothing is fetched here. Pictures are drawn by
# tools/term_svg.py, in the grid and colours of `crema --export-svg`. Commands run in a scratch directory
# with short file names, so that neither the titles nor the output carry a path of this machine.
set -eu
raw=$(cd "$1" && pwd)
repo=$(cd "$(dirname "$0")/../.." && pwd)
out=$repo/docs/shots
PATH=${DOPPIO_BIN:-$repo/target/release}:$PATH
export PATH DOPPIO_OFFLINE=1
work=$(mktemp -d)
cd "$work"
ln -s "$raw/n24l2.vix" n24l2.vix
ln -s "$raw/n24l2_cm_no0004.vdif" cm.vdif
ln -s "$raw/n24l2_de_no0004.vdif" de.vdif
shot() { name=$1; shift; python3 "$repo/tools/term_svg.py" "$out/$name.svg" "$@"; }

shot fx-live --size 110x40 \
    --title '$ doppio fx n24l2.vix --scan No0004 --start 2024-05-23T12:41:47 --input Cm=cm.vdif --input De=de.vdif \' \
    --title '      --zero-clock --channel CH02 --band outer --seconds 2 --live --events ll-outer.jsonl -o ll-outer.json' \
    -- doppio fx n24l2.vix --scan No0004 --start 2024-05-23T12:41:47 --input Cm=cm.vdif --input De=de.vdif \
    --zero-clock --channel CH02 --band outer --seconds 2 --live --events ll-outer.jsonl -o ll-outer.json

# The browser monitor of the same run, for docs/benchmarks/affogato-monitor-ui.png: open it, or
#   chrome --headless=new --force-device-scale-factor=2 --window-size=1050,690 --screenshot=OUT.png file://$work/monitor.html
python3 "$repo/tools/affogato.py" ll-outer.jsonl --html monitor.html
echo "fx-live.svg in $out, the browser monitor in $work/monitor.html"
if grep -lE '/(Users|home|private|tmp)/' "$out"/*.svg; then
    echo "a picture names a path of this machine" >&2
    exit 1
fi
