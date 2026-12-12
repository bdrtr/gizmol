#!/usr/bin/env bash
# Builds gizmol's Python package for the system this runs on, the program in it, into dist/.
#
#   python3 -m pip install "maturin>=1.9,<2"
#   packaging/wheel.sh
#
# The program is built as packaging/pack.sh builds it: for Linux, for every one whose glibc has what it calls
# (maturin finds which; 2.34 for the one built on Ubuntu 22.04); for macOS, for both kinds of processor. Beside the module are the licences of gizmol and of the libraries
# in the program, as in pack.sh's packages.
set -euo pipefail
cd "$(dirname "$0")/.."

# (PYTHON: the one maturin is installed in, where python3 may be another)
python=${PYTHON:-$(command -v python3 || command -v python)}
module=python/src/gizmol
papers=("$module/LICENSE-MIT" "$module/LICENSE-APACHE" "$module/THIRD-PARTY.txt")
trap 'rm -f "${papers[@]}"' EXIT

# Smaller and a little faster than a developer's release build, and slower to make: as pack.sh has it, so that
# what it built is built once.
export CARGO_PROFILE_RELEASE_LTO=thin CARGO_PROFILE_RELEASE_STRIP=symbols

case "$(uname -s)" in
Linux)
    target=$(uname -m)-unknown-linux-gnu
    options=(--target "$target")
    ;;
MINGW* | MSYS*)
    # (as pack.sh: Rust's host, x86-64 or ARM)
    target=$(rustc -vV | sed -n 's/^host: //p')
    options=(--target "$target")
    ;;
Darwin)
    export MACOSX_DEPLOYMENT_TARGET=11.0
    target=aarch64-apple-darwin
    options=(--target universal2-apple-darwin)
    ;;
*)
    echo "no package is made for $(uname -s)" >&2
    exit 1
    ;;
esac

cp LICENSE-MIT LICENSE-APACHE "$module"
"$python" packaging/licences.py "$target" >"$module/THIRD-PARTY.txt"
(cd python && "$python" -m maturin build --locked --release --out ../dist "${options[@]}")
ls -l dist/*.whl
# (a Linux one that is not manylinux PyPI takes not)
if [ "$(uname -s)" = Linux ] && ! ls dist/gizmol-*-manylinux_*.whl >/dev/null 2>&1; then
    echo "the package is for no manylinux: what it calls is in no glibc PyPI knows" >&2
    exit 1
fi
