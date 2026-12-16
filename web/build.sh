#!/usr/bin/env bash
# gizmol in a browser: builds web/pkg (the program as WebAssembly, and the JavaScript that starts it)
# beside web/index.html. To try it, serve web/ and open it in a browser with WebGPU:
#   python3 -m http.server -d web 8096   → http://localhost:8096/?open=4hhb
#
# wasm-bindgen's command must be of the same version as the wasm-bindgen in Cargo.lock:
#   cargo install wasm-bindgen-cli --version <that version> --locked
# WASM_BINDGEN names it, if it is not the one on PATH.
set -euo pipefail
cd "$(dirname "$0")/.."
want=$(grep -A1 '^name = "wasm-bindgen"$' Cargo.lock | grep version | cut -d'"' -f2)
bindgen="${WASM_BINDGEN:-wasm-bindgen}"
have=$("$bindgen" --version | cut -d' ' -f2)
if [ "$have" != "$want" ]; then
  echo "$bindgen is $have, and Cargo.lock has wasm-bindgen $want:" >&2
  echo "  cargo install wasm-bindgen-cli --version $want --locked" >&2
  exit 1
fi
target="${CARGO_TARGET_DIR:-target}"
cargo build --locked --profile "${GIZMOL_WEB_PROFILE:-web}" -p gizmol --target wasm32-unknown-unknown
# (without its functions' names, a twentieth of it: a panic says its file and line all the same)
"$bindgen" --target web --no-typescript --remove-name-section --out-dir web/pkg \
  "$target/wasm32-unknown-unknown/${GIZMOL_WEB_PROFILE:-web}/gizmol.wasm"
# How much of it there is to come, for the page to say (web/index.html).
wc -c < web/pkg/gizmol_bg.wasm > web/pkg/size
cp packaging/gizmol.png web/
ls -l web/pkg/*.wasm
