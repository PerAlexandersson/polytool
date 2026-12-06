#!/usr/bin/env bash
# Resolve both committed graphs, including every platform and optional package.
set -euo pipefail

cd "$(dirname "$0")/.."
for manifest in Cargo.toml fuzz/Cargo.toml; do
    cargo metadata --locked --format-version 1 --manifest-path "$manifest" "$@" >/dev/null
done
