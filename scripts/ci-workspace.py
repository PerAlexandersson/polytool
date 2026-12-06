#!/usr/bin/env python3
"""Make this checkout one Cargo workspace for the CI build and test steps.

The repository root is a package, not a workspace, so every crate under `crates/` would
otherwise be built through its own manifest, each time with the layers below it. CI runs
this script after the `--locked` checks of the committed lockfiles. It

1. appends a `[workspace]` table to `Cargo.toml` with the crates under `crates/` as members
   (`mcp`, `web`, `python` and `fuzz` keep their own manifests and lockfiles);
2. adds the registry packages of `crates/polytool-cli/Cargo.lock` to `Cargo.lock`, so the
   command-line program keeps its locked versions;
3. resolves the workspace and fails unless every registry package that its default build
   and tests use (`cargo tree --workspace`) is one of the committed lockfiles' (same name
   and version); the later steps run with `--locked`. Optional dependencies that no CI
   step enables (the MCP server's `schemars` feature of `polytool-oeis`) resolve freshly.

The changes are for CI only; do not commit them. Run it on a fresh checkout or an export
(`git archive`); it refuses a `Cargo.toml` that already has a workspace or belongs to one.
"""

import pathlib
import subprocess
import sys
import tomllib

ROOT = pathlib.Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "Cargo.toml"
LOCKFILE = ROOT / "Cargo.lock"
CLI_LOCKFILE = ROOT / "crates" / "polytool-cli" / "Cargo.lock"
WORKSPACE_TABLE = """
# Added by scripts/ci-workspace.py for the CI build; not committed.
[workspace]
members = ["crates/*"]
exclude = ["mcp", "web", "python", "fuzz"]
"""


def registry_packages(lockfile: pathlib.Path) -> set[tuple[str, str, str]]:
    """The (name, version, source) of every non-path package of a lockfile."""
    packages = tomllib.loads(lockfile.read_text())["package"]
    return {(p["name"], p["version"], p["source"]) for p in packages if "source" in p}


def package_blocks(text: str) -> list[str]:
    """The `[[package]]` blocks of a lockfile, as text."""
    return ["[[package]]\n" + block.strip() + "\n" for block in text.split("[[package]]")[1:]]


def main() -> int:
    if "workspace" in tomllib.loads(MANIFEST.read_text()):
        sys.exit("Cargo.toml already has a [workspace] table")
    located = subprocess.run(
        ["cargo", "locate-project", "--workspace", "--message-format", "plain"],
        cwd=ROOT, check=True, capture_output=True, text=True,
    ).stdout.strip()
    if pathlib.Path(located).resolve() != MANIFEST:
        sys.exit(f"Cargo.toml belongs to the workspace {located}; run this on a standalone checkout")

    committed = registry_packages(LOCKFILE) | registry_packages(CLI_LOCKFILE)
    locked_names = {name for name, _, _ in registry_packages(LOCKFILE)}
    extra = []
    for block in package_blocks(CLI_LOCKFILE.read_text()):
        package = tomllib.loads(block)["package"][0]
        # A second version of a package already locked could replace the locked one.
        if "source" in package and package["name"] not in locked_names:
            extra.append(block)
    with LOCKFILE.open("a") as lockfile:
        for block in extra:
            lockfile.write("\n" + block)
    with MANIFEST.open("a") as manifest:
        manifest.write(WORKSPACE_TABLE)

    subprocess.run(["cargo", "metadata", "--format-version", "1"], cwd=ROOT, check=True,
                   stdout=subprocess.DEVNULL)
    tree = subprocess.run(
        ["cargo", "tree", "--workspace", "--target", "all", "--edges", "normal,build,dev",
         "--prefix", "none", "--format", "{p}"],
        cwd=ROOT, check=True, capture_output=True, text=True,
    ).stdout
    used = set()
    for line in tree.splitlines():
        fields = line.split()
        # Path packages print their directory: `name vX.Y.Z (/path)`.
        if len(fields) >= 2 and not (len(fields) > 2 and fields[2].startswith("(/")):
            used.add((fields[0], fields[1].removeprefix("v")))
    unlocked = sorted(used - {(name, version) for name, version, _ in committed})
    for name, version in unlocked:
        print(f"not in a committed lockfile: {name} {version}", file=sys.stderr)
    if unlocked:
        return 1
    print(f"workspace resolved: {len(used)} registry packages from the committed lockfiles "
          f"({len(extra)} from crates/polytool-cli/Cargo.lock)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
