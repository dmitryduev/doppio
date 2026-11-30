#!/bin/sh
# One wheel with the Python package `doppio` and the programs `doppio` and `crema`, into dist/:
#
#   tools/build_wheel.sh [arguments of `maturin build`, e.g. --compatibility manylinux_2_28]
#
# maturin builds the extension module only, so the two programs are compiled first and put where
# maturin picks up wheel scripts (crates/doppio-py/pyproject.toml explains). PROFILE=dev builds the dev
# profile (the packaging check of pull requests); CARGO_BUILD_TARGET cross-compiles, cargo and maturin
# both read it. Needs cargo and maturin on PATH.
set -eu
cd "$(dirname "$0")/.."

profile=${PROFILE:-release}
dir=$profile
[ "$profile" = dev ] && dir=debug
out=${CARGO_TARGET_DIR:-target}/${CARGO_BUILD_TARGET:+$CARGO_BUILD_TARGET/}$dir
data=crates/doppio-py/doppio.data

cargo build --locked --profile "$profile" -p doppio-cli -p doppio-tui
rm -rf "$data"
mkdir -p "$data/scripts"
cp "$out/doppio" "$out/crema" "$data/scripts/"
maturin build --locked --profile "$profile" -m crates/doppio-py/Cargo.toml -o dist "$@"
