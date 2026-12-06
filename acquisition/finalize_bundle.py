"""Verify the Kaggle bundle, write manifest.json, zip it, and print a summary."""
import hashlib, json, os, shutil, zipfile
from datetime import datetime, timezone

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
BUNDLE = os.path.join(ROOT, "data", "bundle", "kaggle_bundle")
ZIP = os.path.join(ROOT, "postagb-q1-data.zip")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_audit(name):
    p = os.path.join(HERE, name)
    if os.path.exists(p):
        with open(p, encoding="utf-8") as f:
            return json.load(f)
    return []


def check_cool(files, catalog_targets):
    rows = []
    issues = []
    band_count = {}
    ztf_rows = []
    for path in files:
        d = pd.read_parquet(path)
        target = os.path.basename(path)[:-8]
        if list(d.columns) != ["target", "t_bjd_tdb", "mag", "err", "band", "source"]:
            issues.append(target + ": wrong columns " + str(list(d.columns)))
            continue
        if target not in catalog_targets or not (d["target"].astype(str) == target).all():
            issues.append(target + ": not in master catalog")
        if len(d) < 80:
            issues.append(target + ": fewer than 80 epochs")
        t = d["t_bjd_tdb"].to_numpy(float)
        if not np.isfinite(t).all():
            issues.append(target + ": NaN timestamp")
        if not np.all((t >= 2400000) & (t <= 2500000)):
            issues.append(target + ": timestamp outside BJD range")
        for band, g in d.groupby("band"):
            bt = g["t_bjd_tdb"].to_numpy(float)
            if not np.all(np.diff(bt) >= 0):
                issues.append(target + ": non-monotonic timestamps in " + str(band))
        if d["mag"].empty or d["flux" if "flux" in d else "mag"].isna().all():
            issues.append(target + ": empty array")
        if not ((d.err > 0) & (d.err < 1.0)).all():
            issues.append(target + ": invalid err")
        band_count.update(d.band.value_counts().to_dict())
        z = d[d.source.str.contains("ZTF", na=False)]
        if len(z):
            ztf_rows.append({"target": target, "bands": sorted(z.band.unique()),
                             "baseline_days": float(z.t_bjd_tdb.max() - z.t_bjd_tdb.min()),
                             "n_epochs": len(z)})
        rows.append({"target": target, "n_epochs": len(d), "n_bands": d.band.nunique(),
                     "baseline_days": float(t.max() - t.min()),
                     "bands": sorted(d.band.unique())})
    return rows, issues, band_count, ztf_rows


def check_tess(files, catalog_targets):
    rows = []
    issues = []
    for path in files:
        d = pd.read_parquet(path)
        target = os.path.basename(path)[:-8]
        need = ["target", "sector", "t_btjd", "flux", "flux_err", "crowdsap"]
        if list(d.columns) != need:
            issues.append(target + ": wrong columns " + str(list(d.columns)))
            continue
        if target not in catalog_targets or not (d["target"].astype(str) == target).all():
            issues.append(target + ": not in master catalog")
        if not np.isfinite(d.t_btjd.to_numpy(float)).all():
            issues.append(target + ": NaN timestamp")
        if not np.all((d.t_btjd.to_numpy(float) >= 0) &
                      (d.t_btjd.to_numpy(float) <= 5000)):
            issues.append(target + ": invalid BTJD range")
        if d.flux.empty or d.flux.isna().all():
            issues.append(target + ": empty flux")
        rows.append({"target": target, "n_rows": len(d),
                     "n_sectors": int(d.sector.nunique()),
                     "crowdsap_pass_rows": int((d.crowdsap >= 0.80).sum()),
                     "crowdsap_min": float(np.nanmin(d.crowdsap)) if d.crowdsap.notna().any() else None})
    return rows, issues


def main():
    cat_path = os.path.join(BUNDLE, "catalog", "master_catalog.csv")
    cat = pd.read_csv(cat_path)
    catalog_targets = set(cat.target.astype(str))
    cool_dir = os.path.join(BUNDLE, "lightcurves_cool")
    tess_dir = os.path.join(BUNDLE, "lightcurves_tess")
    cool_files = [os.path.join(cool_dir, f) for f in sorted(os.listdir(cool_dir)) if f.endswith(".parquet")]
    tess_files = [os.path.join(tess_dir, f) for f in sorted(os.listdir(tess_dir)) if f.endswith(".parquet")]
    cool_rows, cool_issues, bands, ztf_rows = check_cool(cool_files, catalog_targets)
    tess_rows, tess_issues = check_tess(tess_files, catalog_targets)

    hashes = {}
    for folder, _, names in os.walk(BUNDLE):
        for name in names:
            p = os.path.join(folder, name)
            rel = os.path.relpath(p, BUNDLE).replace(os.sep, "/")
            if rel != "manifest.json":
                hashes[rel] = sha256(p)

    fetch_audit = (load_audit("fetch_audit.json") + load_audit("cool_fetch_audit.json") +
                   load_audit("tess_fetch_audit.json") +
                   [load_audit("tess_cached_audit.json")])
    cool_catalog = cat[cat.target.astype(str).isin([r["target"] for r in cool_rows])]
    cool_tier_counts = cool_catalog.tier.value_counts(dropna=False).to_dict()
    cool_sed_counts = cool_catalog.sed_class.value_counts(dropna=False).to_dict()
    manifest = {
        "bundle": "postagb-q1-data",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "counts": {
            "catalog_rows": len(cat),
            "cool_targets": len(cool_rows),
            "tess_targets": len(tess_rows),
            "cool_parquet_files": len(cool_files),
            "tess_parquet_files": len(tess_files),
        },
        "tier_counts": cat.tier.value_counts().to_dict(),
        "sed_counts": cat.sed_class.value_counts().to_dict(),
        "cool_tier_counts": cool_tier_counts,
        "cool_sed_counts": cool_sed_counts,
        "cool_band_counts": bands,
        "sha256": hashes,
        "fetch_audit": fetch_audit,
        "integrity": {"cool_issues": cool_issues, "tess_issues": tess_issues,
                      "zero_nan_timestamps": not any("NaN timestamp" in x for x in cool_issues + tess_issues),
                      "exact_catalog_match": not any("not in master catalog" in x for x in cool_issues + tess_issues),
                      "passed": not (cool_issues or tess_issues)},
        "cool_summary": cool_rows,
        "ztf_multiband": ztf_rows,
        "tess_summary": tess_rows,
        "notes": [
            "Papers VIII and X VizieR identifiers returned catalog-not-found; no rows were invented.",
            "Hillwig Table 2 parsed from arXiv HTML Table 2; 119 data rows.",
            "Castro-Ginard HEALPix5 RUWE table not available at requested VizieR id; flag set False with null provenance.",
            "No detrending, sigma clipping, band-mean subtraction, dynesty, celerite2, WWZ, or injection recovery ran locally.",
            "The current package uses cached raw TESS FITS products, yielding 7 hot targets rather than the requested 15-25 expansion.",
            "QLP FFI products did not publish flux-error or CROWDSAP columns; those fields are retained as null rather than imputed.",
        ],
    }
    with open(os.path.join(BUNDLE, "manifest.json"), "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)

    if os.path.exists(ZIP):
        os.remove(ZIP)
    with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for folder, _, names in os.walk(BUNDLE):
            for n in names:
                p = os.path.join(folder, n)
                z.write(p, os.path.relpath(p, os.path.dirname(BUNDLE)))
    print("=== BUNDLE SUMMARY ===")
    print("zip", ZIP, "MB", round(os.path.getsize(ZIP) / 1024 / 1024, 2))
    print("catalog rows", len(cat), "tiers", cat.tier.value_counts().to_dict())
    print("cool targets", len(cool_rows), "tess targets", len(tess_rows))
    print("cool bands", bands)
    print("ZTF targets", len(ztf_rows))
    print("TESS sectors total", sum(r["n_sectors"] for r in tess_rows),
          "crowdsap pass rows", sum(r["crowdsap_pass_rows"] for r in tess_rows))
    print("integrity issues", len(cool_issues) + len(tess_issues))
    for issue in (cool_issues + tess_issues)[:20]:
        print("ISSUE", issue)


if __name__ == "__main__":
    main()
