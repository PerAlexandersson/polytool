#!/usr/bin/env bash
# Run in a standalone checkout, before creating the temporary CI workspace.
set -euo pipefail

for dir in . crates/polytool-cli fuzz mcp web python; do
    cargo metadata --locked --format-version 1 --manifest-path "$dir/Cargo.toml" "$@" >/dev/null
done
