#!/usr/bin/env python3
"""Build the installable Blender extension ZIP.

Usage (any Python 3.8+, or Blender's bundled Python):

    python build_zip.py [--outdir dist]

The ZIP contains a single top-level folder ``quantum_chem_renderer/`` holding
``blender_manifest.toml``, ``__init__.py`` and the two packages, which is what
both the extension installer and the legacy add-on installer expect.
"""

from __future__ import annotations

import argparse
import hashlib
import os
import sys
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
PACKAGE = "quantum_chem_renderer"

EXCLUDE_DIRS = {"__pycache__", ".git", ".idea", ".vscode", "tests", "build",
                "dist", ".pytest_cache", "docs"}
EXCLUDE_SUFFIXES = (".pyc", ".pyo", ".blend1", ".orig", ".rej", ".log")
EXCLUDE_NAMES = {"build_zip.py", "smoke_test.py", "run_tests.py",
                 ".DS_Store", "Thumbs.db"}


def read_version(init_path: str) -> str:
    with open(init_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("__version__"):
                return line.split("=", 1)[1].strip().strip('"\'')
    return "0.0.0"


def collect(root: str):
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in EXCLUDE_DIRS)
        for name in sorted(filenames):
            if name in EXCLUDE_NAMES or name.endswith(EXCLUDE_SUFFIXES):
                continue
            full = os.path.join(dirpath, name)
            rel = os.path.relpath(full, os.path.dirname(root))
            yield full, rel.replace(os.sep, "/")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", default=os.path.join(HERE, "dist"))
    ap.add_argument("--name", default=None)
    args = ap.parse_args()

    src = os.path.join(HERE, PACKAGE)
    if not os.path.isdir(src):
        print("error: %s not found" % src, file=sys.stderr)
        return 1
    manifest = os.path.join(src, "blender_manifest.toml")
    if not os.path.isfile(manifest):
        print("error: blender_manifest.toml missing", file=sys.stderr)
        return 1

    version = read_version(os.path.join(src, "__init__.py"))
    os.makedirs(args.outdir, exist_ok=True)
    zip_name = args.name or "%s-%s.zip" % (PACKAGE, version)
    zip_path = os.path.join(args.outdir, zip_name)

    files = list(collect(src))
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED,
                         compresslevel=9) as zf:
        for full, rel in files:
            zf.write(full, rel)

    size = os.path.getsize(zip_path)
    with open(zip_path, "rb") as fh:
        digest = hashlib.sha256(fh.read()).hexdigest()
    print("Wrote %s" % zip_path)
    print("  version : %s" % version)
    print("  files   : %d" % len(files))
    print("  size    : %.1f kB" % (size / 1024.0))
    print("  sha256  : %s" % digest)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
