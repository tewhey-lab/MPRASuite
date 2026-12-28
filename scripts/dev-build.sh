#!/bin/bash
# Build the native module in release mode and place it in the source tree, so that
#   PYTHONPATH=python python -m mprasuite.cli ...
# runs the code you are editing. Set CARGO_TARGET_DIR to keep build products off slow storage.
set -euo pipefail
root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
export PYO3_PYTHON=${PYO3_PYTHON:-$(command -v python3)}
target=${CARGO_TARGET_DIR:-$root/rust/target}
cargo build --release --manifest-path "$root/rust/Cargo.toml" -p mpra-py "$@"
cp "$target/release/lib_native.so" "$root/python/mprasuite/_native.abi3.so.tmp"
mv "$root/python/mprasuite/_native.abi3.so.tmp" "$root/python/mprasuite/_native.abi3.so"
echo "built $root/python/mprasuite/_native.abi3.so"
