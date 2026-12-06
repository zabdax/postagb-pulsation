import json, os, zipfile
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
BUNDLE = os.path.join(ROOT, "data", "bundle", "kaggle_bundle")
ZIP = os.path.join(ROOT, "postagb-q1-data.zip")

cat = pd.read_csv(os.path.join(BUNDLE, "catalog", "master_catalog.csv"))
catalog = set(cat.target.astype(str))
issues = []
cool = []
for name in sorted(os.listdir(os.path.join(BUNDLE, "lightcurves_cool"))):
    if not name.endswith(".parquet"):
        continue
    target = name[:-8]
    d = pd.read_parquet(os.path.join(BUNDLE, "lightcurves_cool", name))
    if list(d.columns) != ["target", "t_bjd_tdb", "mag", "err", "band", "source"]:
        issues.append(target + ": cool schema")
    if target not in catalog or not (d.target.astype(str) == target).all():
        issues.append(target + ": cool catalog identity")
    if len(d) < 80 or not np.isfinite(d.t_bjd_tdb).all():
        issues.append(target + ": cool size/timestamp")
    if not np.all((d.t_bjd_tdb >= 2400000) & (d.t_bjd_tdb <= 2500000)):
        issues.append(target + ": cool BJD range")
    if not ((d.err > 0) & (d.err < 1)).all():
        issues.append(target + ": cool error range")
    cool.append(target)
tess = []
for name in sorted(os.listdir(os.path.join(BUNDLE, "lightcurves_tess"))):
    if not name.endswith(".parquet"):
        continue
    target = name[:-8]
    d = pd.read_parquet(os.path.join(BUNDLE, "lightcurves_tess", name))
    if list(d.columns) != ["target", "sector", "t_btjd", "flux", "flux_err", "crowdsap"]:
        issues.append(target + ": TESS schema")
    if target not in catalog or not (d.target.astype(str) == target).all():
        issues.append(target + ": TESS catalog identity")
    if not np.isfinite(d.t_btjd).all() or d.flux.isna().all():
        issues.append(target + ": TESS timestamp/flux")
    if not np.all((d.t_btjd >= 0) & (d.t_btjd <= 5000)):
        issues.append(target + ": TESS BTJD range")
    tess.append(target)
with open(os.path.join(BUNDLE, "manifest.json"), encoding="utf-8") as f:
    manifest = json.load(f)
if not manifest["integrity"]["passed"]:
    issues.append("manifest integrity passed=false")
with zipfile.ZipFile(ZIP) as z:
    entries = set(z.namelist())
required = {
    "kaggle_bundle/manifest.json",
    "kaggle_bundle/config/cuts_v3.yaml",
    "kaggle_bundle/config/priors_v3.yaml",
    "kaggle_bundle/catalog/master_catalog.csv",
    "kaggle_bundle/asassn_ml/README.txt",
}
if not required.issubset(entries):
    issues.append("zip missing required entries")
print("catalog_rows", len(cat))
print("cool_targets", len(cool), cool)
print("tess_targets", len(tess), tess)
print("zip_bytes", os.path.getsize(ZIP), "zip_entries", len(entries))
print("issues", len(issues))
for x in issues:
    print("ISSUE", x)
raise SystemExit(1 if issues else 0)
