#!/usr/bin/env python3
"""Zip data/bundle/kaggle_bundle/ into postagb-q1-data.zip.

The pipeline was originally run from this zip (as a Kaggle Dataset and in the
postagb-pulsation-audit-compute GitHub Actions workflow). The repository
versions the extracted folder instead, so every file is diffable and
checksummed in data/SHA256SUMS. Use this script only if you want to run the
pipeline on Kaggle or another host that expects the zip.

The zip's member names match the original (kaggle_bundle/...). Its own
SHA-256 differs from the original archive because zip headers store
timestamps; the member contents are byte-identical.
"""
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "data" / "bundle" / "kaggle_bundle"
OUT = ROOT / "postagb-q1-data.zip"

with zipfile.ZipFile(OUT, "w", compression=zipfile.ZIP_DEFLATED) as zf:
    for path in sorted(SRC.rglob("*")):
        if path.is_file():
            zf.write(path, Path("kaggle_bundle") / path.relative_to(SRC))
print(f"wrote {OUT.name} ({OUT.stat().st_size / 1e6:.2f} MB)")
