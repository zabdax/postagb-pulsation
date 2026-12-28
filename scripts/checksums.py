#!/usr/bin/env python3
"""Write or verify SHA-256 manifests for the frozen parts of the repository.

Manifests (sha256sum-compatible, paths relative to the manifest's folder):
  data/SHA256SUMS          every input file under data/
  results/v37/SHA256SUMS   every frozen v3.7 deliverable
  pipeline/SHA256SUMS      the authoritative pipeline and its history
  results/validation_v39_rn/SHA256SUMS   the v3.9 red-noise audit outputs
  results/{revision_r*,errors_0015,summary_main}/SHA256SUMS   the v4.0 analysis

Usage:
  python scripts/checksums.py --check   # exit 1 on any mismatch (default)
  python scripts/checksums.py --write   # regenerate after an intentional change

The same manifests can be checked without Python:
  (cd data && sha256sum -c SHA256SUMS)
"""
from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFESTS = [ROOT / "data", ROOT / "results" / "v37", ROOT / "pipeline", ROOT / "results" / "validation_v39_rn"]
MANIFESTS += [ROOT / "results" / d for d in ("revision_r2", "revision_r4", "revision_r5", "revision_r8", "revision_r10", "revision_r11", "errors_0015", "summary_main")]   # v4.0
NAME = "SHA256SUMS"


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def tracked_files(folder: Path) -> list[Path]:
    return sorted(
        p for p in folder.rglob("*")
        if p.is_file() and p.name != NAME and "__pycache__" not in p.parts
    )


def write(folder: Path) -> int:
    lines = [f"{digest(p)}  {p.relative_to(folder).as_posix()}" for p in tracked_files(folder)]
    (folder / NAME).write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    print(f"wrote {folder.relative_to(ROOT).as_posix()}/{NAME} ({len(lines)} files)")
    return 0


def check(folder: Path) -> int:
    manifest = folder / NAME
    rel = folder.relative_to(ROOT).as_posix()
    if not manifest.exists():
        print(f"[FAIL] {rel}: no {NAME}")
        return 1
    expected = {}
    for line in manifest.read_text(encoding="utf-8").splitlines():
        if line.strip():
            h, name = line.split(maxsplit=1)
            expected[name.strip()] = h
    actual = {p.relative_to(folder).as_posix(): p for p in tracked_files(folder)}
    bad = [n for n, h in expected.items() if n not in actual or digest(actual[n]) != h]
    extra = sorted(set(actual) - set(expected))
    for n in bad:
        print(f"[FAIL] {rel}/{n}: missing or modified")
    for n in extra:
        print(f"[FAIL] {rel}/{n}: not in manifest")
    status = "PASS" if not bad and not extra else "FAIL"
    print(f"[{status}] {rel}: {len(expected) - len(bad)}/{len(expected)} files match")
    return 0 if status == "PASS" else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--write", action="store_true", help="regenerate manifests")
    ap.add_argument("--check", action="store_true", help="verify manifests (default)")
    args = ap.parse_args()
    fn = write if args.write else check
    return max(fn(folder) for folder in MANIFESTS)


if __name__ == "__main__":
    sys.exit(main())
