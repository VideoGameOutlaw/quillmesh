#!/bin/sh
# Builds the WebAssembly module into web/dist/.
set -eu
cd "$(dirname "$0")/.."
: "${CARGO_TARGET_DIR:=$(pwd)/target}"
export CARGO_TARGET_DIR
cargo build --release --target wasm32-unknown-unknown --manifest-path web/wasm/Cargo.toml
mkdir -p web/dist
cp "$CARGO_TARGET_DIR/wasm32-unknown-unknown/release/quillmesh_wasm.wasm" web/dist/quillmesh.wasm
ls -l web/dist/quillmesh.wasm
