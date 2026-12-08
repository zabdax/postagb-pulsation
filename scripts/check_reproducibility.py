#!/usr/bin/env python3
"""One-command reproducibility check (Level 0 + Level 1 in the README).

  1. Checksums   data/, results/v37/, pipeline/ and results/validation_v39_rn/ match
                 their SHA256SUMS.
  2. Values      results/summary_tables/* are regenerated from results/v37/,
                 results/validation_v37_stress/, results/validation_v38_final/ and
                 results/validation_v39_rn/
                 by scripts/compute_verified_values.py and must be byte-identical
                 to the committed files.
  3. Ledger      docs/NUMBERS.md agrees with results/summary_tables/summary_values_v38.json.

Runs offline in well under a minute and needs only numpy, pandas, pyarrow and scipy.
It never refits a model. Committed files are restored if a rebuild differs.
"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PY = sys.executable


def generated_files():
    return sorted((ROOT / "results" / "summary_tables").glob("*"))


def run(args):
    proc = subprocess.run([PY, *args], cwd=ROOT, capture_output=True, text=True)
    return proc.returncode, proc.stdout + proc.stderr


def main():
    results = []

    code, out = run(["scripts/checksums.py", "--check"])
    print(out.strip())
    results.append(("checksums of frozen data, results and pipeline", code == 0))

    before = {p: p.read_bytes() for p in generated_files()}
    code, out = run(["scripts/compute_verified_values.py"])
    after = {p: p.read_bytes() for p in generated_files()}
    changed = [p.relative_to(ROOT).as_posix() for p in before if after.get(p) != before[p]]
    extra = [p.relative_to(ROOT).as_posix() for p in after if p not in before]
    for p in after:
        if p not in before:
            p.unlink()
    for p, data in before.items():
        p.write_bytes(data)
    if code != 0:
        print(out)
    for name in changed:
        print(f"[FAIL] regenerated {name} differs from the committed file")
    for name in extra:
        print(f"[FAIL] regenerated unexpected file {name}")
    results.append((
        "summary CSVs, classifications and verified values regenerate byte-identically",
        code == 0 and bool(before) and not changed and not extra,
    ))

    code, out = run(["-c", (
        "import pathlib, sys;"
        "t = pathlib.Path('docs/NUMBERS.md').read_text(encoding='utf-8');"
        "sys.exit(0 if ', 0 mismatches' in t else 1)"
    )])
    results.append(("docs/NUMBERS.md reports zero mismatches", code == 0))

    print()
    for label, ok in results:
        print(f"[{'PASS' if ok else 'FAIL'}] {label}")
    passed = all(ok for _, ok in results)
    print(f"\nREPRODUCIBILITY CHECK: {'PASS' if passed else 'FAIL'}")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
