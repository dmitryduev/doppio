#!/bin/sh
# Regenerates the README pictures (160x48 frames) from the REAL GR035 scene: Mars Express, 2013-12-28/29, from
# its VEX file and uplink table through the doppio pipeline. Needs the data store (`doppio data fetch` fills it):
#
#     DOPPIO_DATA=data crates/doppio-tui/docs/render.sh        # from the repository root; default store: ./data
#
# Everything runs offline and with relative paths, so that no local path ends up in a picture.
set -e
cd "$(dirname "$0")/../../.."
export DOPPIO_DATA="${DOPPIO_DATA:-data}" DOPPIO_OFFLINE=1
export CREMA_SETTINGS=/dev/null    # the defaults, whatever the settings of whoever runs this
V=crates/doppio-io/tests/data
cargo build --quiet -p doppio-tui
svg() {
    name=$1
    shift
    target/debug/crema $V/GR035.vix --spacecraft mex --near-field 'M36*,MEXFLYBY' --uplink $V/ramp.mex \
        --export-svg "crates/doppio-tui/docs/$name.svg" --size 160x48 "$@"
}
svg boot --screen boot --t 1
svg mission --screen mission --t 0.50134    # 06:07 UTC: in a Mars Express scan (06:05 is on the calibrator)
svg orrery --screen orrery
svg orrery-mars --screen orrery --zoom 1 --t 0.5435    # 07:09 UTC: the Phobos flyby
svg orrery-moon --screen orrery --zoom 2
svg globe --screen globe
svg wavefront --screen wavefront
svg observables --screen observables
svg observables-terms --screen observables --mode 1
svg uv --screen uv --t 0.9
svg museum --screen museum                              # measures the 33 defects: a few seconds
svg museum-toggled --screen museum --legacy double-shapiro,ephemeris-de405
svg data --screen data
svg papers --screen papers
svg help --screen wavefront --help-overlay
# explore mode at the same hour: Mars Express ten minutes before it passed Phobos
explore() {
    name=$1
    shift
    target/debug/crema --at 2013-12-29T07:00:00 --export-svg "crates/doppio-tui/docs/$name.svg" --size 160x48 "$@"
}
explore explore-spacecraft --screen spacecraft
explore explore-sky --screen spacecraft --mode 2 --zoom 0
explore explore-sites --screen sites --station Hh
explore explore-fan --screen sites --mode 3 --keys /,v,l,b,a,enter
# the solar-system view about Mars (c three times: the Earth, the spacecraft, the body it orbits) and at its widest
explore explore-solar-orbit --screen spacecraft --keys c,c,c
explore explore-solar-wide --screen spacecraft --zoom 58
# the Plan tab: Mars Express over the range of GR035 from six of its stations, and that plan opened on the
# experiment screens (which writes the VEX file of the plan into the working directory)
plan() {
    name=$1
    shift
    target/debug/crema --at 2013-12-28T18:00:00 --stations Hh,On,Ur,Hb,Ys,T6 --screen plan \
        --export-svg "crates/doppio-tui/docs/$name.svg" --size 160x48 "$@"
}
plan explore-plan
plan explore-plan-calibrators --mode 2
plan explore-plan-schedule --mode 3 --zoom 1
plan explore-plan-uv --mode 4
plan explore-plan-opened --keys o,3
rm -f mex13362.vex
# a mission that is flying: JUICE on 2027-03-01, the day the main README plans (its orbit must be in the store:
# `doppio plan juice --from 2027-03-01 --to 2027-03-02` fetches it)
juice() {
    name=$1
    at=$2
    shift 2
    target/debug/crema --craft juice --at "$at" --export-svg "crates/doppio-tui/docs/$name.svg" --size 160x48 "$@"
}
juice explore-juice 2027-03-01T20:00:00 --screen spacecraft
juice explore-juice-sky 2027-03-01T20:00:00 --screen spacecraft --mode 2 --zoom 0
juice explore-juice-evn 2027-03-01T20:00:00 --screen sites --network evn
juice explore-juice-plan 2027-03-01T12:00:00 --screen plan --stations Ef,Mc,On,Ys,Hh
# the frames no command line reaches come from the tests: here the proposals of an agent
CREMA_FRAMES="$PWD/crates/doppio-tui/docs" cargo test --quiet -p doppio-tui --test explore proposals_from >/dev/null
mv crates/doppio-tui/docs/proposals.svg crates/doppio-tui/docs/explore-proposals.svg
rm -f crates/doppio-tui/docs/proposals-decided.svg
# Optional public BL Lac UVFITS. The screenshot contains the source label, never the path.
if test -n "${CREMA_BL_LAC:-}"; then
    target/debug/crema --image "$CREMA_BL_LAC" --cell 0.1 --deconvolve clean --iterations 1000 \
        --threshold 0.003 --zoom 1 --size 160x48 --export-svg "target/crema-image-$$.svg"
    mv "target/crema-image-$$.svg" crates/doppio-tui/docs/image.svg
fi
if grep -lE '/(Users|home)/' crates/doppio-tui/docs/*.svg; then
    echo "a local path got into the pictures above" >&2
    exit 1
fi
