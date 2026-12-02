#!/usr/bin/env bash
# Stage the complete static site of the web application:
#   index.html, favicon.svg, app.css, js/*.js,
#   pkg/polytool_web.js, pkg/polytool_web_bg.wasm and provenance.json.
#
# Usage: web/stage-site.sh OUTPUT_DIR [WASM_DIR]
#
# WASM_DIR is a built no-modules bundle (web/build.sh); without it the bundle
# is built first into $POLYTOOL_WASM_DIR (default $CARGO_TARGET_DIR/web-pkg).
# OUTPUT_DIR must be empty or absent; keep it outside the source checkout.
# Check the staged copy with
#   POLYTOOL_SITE_DIR=OUTPUT_DIR node --test web/tests/site-bundle.test.cjs
set -euo pipefail

script_dir="$(CDPATH='' cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
if [[ $# -lt 1 || $# -gt 2 ]]; then
  echo "usage: $0 OUTPUT_DIR [WASM_DIR]" >&2
  exit 2
fi
output_dir="$1"
if [[ $# -eq 2 ]]; then
  wasm_dir="$2"
else
  export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-${XDG_CACHE_HOME:-$HOME/.cache}/polytool/target}"
  wasm_dir="${POLYTOOL_WASM_DIR:-$CARGO_TARGET_DIR/web-pkg}"
  POLYTOOL_WASM_DIR="$wasm_dir" bash "$script_dir/build.sh"
fi
for file in polytool_web.js polytool_web_bg.wasm package.json; do
  if [[ ! -f $wasm_dir/$file ]]; then
    echo "missing $wasm_dir/$file (build the bundle with web/build.sh)" >&2
    exit 1
  fi
done
if [[ -e $output_dir && -n "$(ls -A "$output_dir")" ]]; then
  echo "$output_dir is not empty" >&2
  exit 1
fi

# The bundle must come from this source: its package version is the crate's.
crate_version="$(sed -n 's/^version *= *"\([^"]*\)".*/\1/p' "$script_dir/Cargo.toml" | head -n 1)"
bundle_version="$(sed -n 's/^ *"version": *"\([^"]*\)".*/\1/p' "$wasm_dir/package.json" | head -n 1)"
if [[ $bundle_version != "$crate_version" ]]; then
  echo "the WASM bundle is version $bundle_version, the web crate $crate_version" >&2
  exit 1
fi

mkdir -p "$output_dir/js" "$output_dir/pkg"
cp "$script_dir/index.html" "$script_dir/favicon.svg" "$script_dir/app.css" "$output_dir/"
cp "$script_dir"/js/*.js "$output_dir/js/"
cp -R "$script_dir/vendor" "$output_dir/vendor"
cp "$wasm_dir/polytool_web.js" "$wasm_dir/polytool_web_bg.wasm" "$output_dir/pkg/"

# Provenance: source commit, versions and the SHA-256 of every staged file.
commit="${GITHUB_SHA:-$(git -C "$script_dir" rev-parse HEAD 2>/dev/null || echo unknown)}"
asset_version="$(sed -n "s/^const ASSET_VERSION = '\([^']*\)';.*/\1/p" "$script_dir/js/config.js" | head -n 1)"
rustc_version="$(rustc --version 2>/dev/null || echo unknown)"
wasm_pack_version="$("${WASM_PACK:-wasm-pack}" --version 2>/dev/null || echo unknown)"
provenance="$(mktemp)"
{
  printf '{\n'
  printf '  "schema": "polytool.web-site.v1",\n'
  printf '  "source_commit": "%s",\n' "$commit"
  printf '  "web_crate_version": "%s",\n' "$crate_version"
  printf '  "asset_version": "%s",\n' "$asset_version"
  printf '  "rustc": "%s",\n' "$rustc_version"
  printf '  "wasm_pack": "%s",\n' "$wasm_pack_version"
  printf '  "files": {\n'
  (cd "$output_dir" && find . -type f | LC_ALL=C sort | sed 's|^\./||') |
    while read -r file; do
      printf '    "%s": "%s",\n' "$file" "$(sha256sum "$output_dir/$file" | cut -d' ' -f1)"
    done | sed '$ s/,$//'
  printf '  }\n'
  printf '}\n'
} > "$provenance"
mv "$provenance" "$output_dir/provenance.json"
chmod 644 "$output_dir/provenance.json"
printf 'Staged site: %s (commit %s)\n' "$output_dir" "$commit"
