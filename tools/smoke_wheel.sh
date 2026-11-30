#!/bin/sh
# Installs a wheel into a fresh virtual environment and checks what a user gets from it: the two
# programs, the Python package, and the workspace version in all three.
#
#   tools/smoke_wheel.sh dist/*.whl          (PYTHON=python3.12 picks the interpreter)
set -eu
wheel=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
root=$(cd "$(dirname "$0")/.." && pwd)
version=$(sed -n 's/^version = "\(.*\)"/\1/p' "$root/Cargo.toml")

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
venv=$tmp/venv
"${PYTHON:-python3}" -m venv "$venv"
"$venv/bin/pip" install --quiet "$wheel"
cd "$venv"                                   # not the repository: the import must be the installed one

test "$(bin/doppio --version)" = "doppio $version"
test "$(bin/crema --version)" = "crema $version"
bin/crema --help > /dev/null
# a bundled catalogue comes out of the installed program: empty store, no network
DOPPIO_DATA="$tmp/store" DOPPIO_OFFLINE=1 bin/doppio -q data fetch gpt3 > /dev/null
test -s "$tmp/store/vmf3/gpt3_5.grd"
bin/python - "$root" "$version" <<'EOF'
import sys

import doppio

root, version = sys.argv[1:]
assert doppio.__version__ == version, doppio.__version__
exp = doppio.Experiment(f"{root}/crates/doppio-io/tests/data/GR035.vix")  # a real call that needs no data store
assert (exp.name, exp.scans, len(exp.stations)) == ("GR035", 579, 29), (exp.name, exp.scans, len(exp.stations))
print(f"ok: doppio {doppio.__version__} from {doppio.__file__}")
EOF
