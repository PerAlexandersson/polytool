#!/usr/bin/env python3
"""Build a maturin source distribution with the lockfile for its shipped members."""

import argparse
import gzip
from pathlib import Path
import subprocess
import tarfile
import tempfile
import tomllib


def pins(lockfile):
    with lockfile.open("rb") as stream:
        return {(p["name"], p["version"], p.get("source"), p.get("checksum"))
                for p in tomllib.load(stream)["package"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    out = parser.parse_args().out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    project = Path(__file__).resolve().parents[1]
    with tempfile.TemporaryDirectory(dir=out) as temporary:
        stage = Path(temporary)
        subprocess.run(["maturin", "sdist", "--out", stage], cwd=project / "python", check=True)
        (archive,) = stage.glob("*.tar.gz")
        with tarfile.open(archive) as source:
            source.extractall(stage, filter="data")
            root = stage / archive.name.removesuffix(".tar.gz")
            # Maturin prunes workspace members but copies the whole workspace lock.
            # Cargo removes unused entries while keeping all shipped dependencies pinned.
            metadata = ["cargo", "metadata", "--format-version", "1", "--manifest-path",
                        root / "python/Cargo.toml"]
            subprocess.run(metadata, stdout=subprocess.DEVNULL, check=True)
            lock = root / "Cargo.lock"
            if pins(lock) - pins(project / "Cargo.lock"):
                raise ValueError("the source distribution resolved a package outside the workspace lock")
            subprocess.run([*metadata, "--locked"], stdout=subprocess.DEVNULL, check=True)

            # Preserve maturin's archive order, file modes, timestamps and package metadata.
            packed = stage / "locked.tar.gz"
            with packed.open("wb") as file, gzip.GzipFile(
                filename="", fileobj=file, mode="wb", mtime=0
            ) as compressed, tarfile.open(fileobj=compressed, mode="w") as dest:
                for member in source.getmembers():
                    if member.name == f"{root.name}/Cargo.lock":
                        member.size = lock.stat().st_size
                        with lock.open("rb") as stream:
                            dest.addfile(member, stream)
                    else:
                        dest.addfile(member, source.extractfile(member) if member.isfile() else None)
        packed.replace(out / archive.name)
        print(out / archive.name)


if __name__ == "__main__":
    main()
