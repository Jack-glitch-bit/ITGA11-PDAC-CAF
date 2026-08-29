#!/usr/bin/env python3
from __future__ import annotations

import hashlib
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "SHA256SUMS.txt"


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def main() -> int:
    failures = []
    checked = 0
    for raw in MANIFEST.read_text(encoding="utf-8").splitlines():
        if not raw.strip() or raw.startswith("#"):
            continue
        expected, relative = raw.split("  ", 1)
        path = ROOT / relative
        if not path.is_file():
            failures.append(f"missing: {relative}")
        elif digest(path).lower() != expected.lower():
            failures.append(f"mismatch: {relative}")
        checked += 1
    if failures:
        print("\n".join(failures), file=sys.stderr)
        return 1
    print(f"All checksums passed ({checked} files)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
