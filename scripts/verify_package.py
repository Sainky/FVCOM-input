#!/usr/bin/env python3
"""Verify bundled source data against the package manifest."""

import hashlib
import json
from pathlib import Path
import sys


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def main():
    root = Path(__file__).resolve().parents[1]
    manifest = json.loads((root / "data" / "manifest.json").read_text(encoding="utf-8"))
    for item in manifest["files"]:
        path = root / item["path"]
        if not path.is_file() or path.stat().st_size != item["bytes"] or digest(path) != item["sha256"]:
            print(f"Data check failed: {item['path']}", file=sys.stderr)
            return 1
    print(f"Verified {len(manifest['files'])} bundled data files.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
