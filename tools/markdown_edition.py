#!/usr/bin/env python3
"""Check GitHub math formatting against the archived Markdown used by the proofs."""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import shutil
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
EDITION = Path("data/manuscript_editions/github-math")
RECEIPT_SHA256 = "1c1ca7215b4cd6f0a7c24fb585b48ec7f2c1728f73b43870c1bac52bf20e7ab4"
BASE = "7dc1819dd8d1f230e687ffd91a9ffcdc08401a72"


def check(data, expected, name):
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError("Checksum mismatch for " + str(name))


def verify(root):
    """Check both editions of every file before writing any of the originals."""
    raw = (root / EDITION / "receipt.json").read_bytes()
    check(raw, RECEIPT_SHA256, "Markdown receipt")
    info = json.loads(raw)
    if info["source_commit"] != BASE or info["schema"] != "github-math/v1":
        raise ValueError("Unexpected Markdown edition")
    archive = root / EDITION / "originals.zip"
    check(archive.read_bytes(), info["archive_sha256"], archive)
    originals = {}
    with ZipFile(archive) as z:
        if sorted(z.namelist()) != sorted(info["files"]):
            raise ValueError("Original Markdown inventory mismatch")
        for name, hashes in info["files"].items():
            p = PurePosixPath(name)
            target = root / p
            if (p.is_absolute() or p.as_posix() != name or ".." in p.parts
                    or p.parts[0] not in {"evidence", "supplements"}
                    or p.suffix != ".md" or "\\" in name or target.resolve() != target):
                raise ValueError("Invalid Markdown path " + name)
            check(target.read_bytes(), hashes["github_sha256"], name)
            originals[name] = z.read(name)
            check(originals[name], hashes["original_sha256"], "original " + name)
    return originals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check", action="store_true", help="check both editions without writing (default)")
    group.add_argument("--stage", type=Path, help="copy the repository to a new directory for verification")
    group.add_argument("--restore-originals", action="store_true",
                       help="restore archived Markdown in place in a disposable checkout")
    args = parser.parse_args()
    originals = verify(ROOT)
    print(f"Verified {len(originals)} GitHub pages and their original evidence files.")
    if not (args.stage or args.restore_originals):
        return
    target = ROOT
    if args.stage:
        target = args.stage.resolve()
        if target == ROOT or ROOT in target.parents:
            raise ValueError("Choose a new directory outside the repository")
        shutil.copytree(ROOT, target, symlinks=True,
                        ignore=shutil.ignore_patterns(".git", ".cache", "__pycache__", "node_modules"))
        verify(target)
    for name, data in originals.items():
        dest = target / name
        # Replace the copy, never write through a hard link to another checkout.
        tmp = dest.with_name(dest.name + ".restoring")
        with tmp.open("xb") as out:
            out.write(data)
        tmp.replace(dest)
        if dest.read_bytes() != data:
            raise OSError("Failed to restore " + name)
    print(f"Original Markdown ready for the historical checks in {target}")


if __name__ == "__main__":
    main()
