"""Fetch raw TESS sectors for the Tier C hot sample.

No detrending is applied.  SPOC PDCSAP_FLUX is preferred; QLP SAP_FLUX is the
documented fallback.  Downloads use curl with resume because the MAST transfer
in this environment truncates long connections.
"""
import json, os, re, subprocess, time
from datetime import datetime, timezone

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from astropy.table import Table

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
BUNDLE = os.path.join(ROOT, "data", "bundle", "kaggle_bundle")
OUT = os.path.join(BUNDLE, "lightcurves_tess")
FITS = os.path.join(HERE, "tess_fits")
os.makedirs(OUT, exist_ok=True)
os.makedirs(FITS, exist_ok=True)
BASE = "https://mast.stsci.edu/api/v0.1/Download/file?uri="
AUDIT = []
PREVIOUS = ["IRAS01005+7910", "IRAS22023+5249", "IRAS22495+5134",
            "IRAS07171+1823", "IRAS19336-0400", "IRAS16594-4656"]


def audit(target, status, n_sectors, note, url=""):
    AUDIT.append({"target": target, "url": url, "status": status,
                  "n_sectors": int(n_sectors), "note": note,
                  "utc": datetime.now(timezone.utc).isoformat()})


def fetch(uri, expected, dest):
    for attempt in range(14):
        have = os.path.getsize(dest) if os.path.exists(dest) else 0
        if have >= expected:
            return True
        cmd = ["curl.exe", "-sS", "-L", "-C", "-", "--max-time", "240",
               "--connect-timeout", "30", "-A", "Mozilla/5.0", "-o", dest, BASE + uri]
        try:
            subprocess.run(cmd, check=False, timeout=300,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        except subprocess.TimeoutExpired:
            pass
        now = os.path.getsize(dest) if os.path.exists(dest) else 0
        if now <= have and attempt > 2:
            time.sleep(2)
    return os.path.exists(dest) and os.path.getsize(dest) >= expected


def read_lc(path, target, sector):
    tab = Table.read(path, format="fits", hdu=1)
    if "PDCSAP_FLUX" in tab.colnames:
        flux_col, err_col = "PDCSAP_FLUX", "PDCSAP_FLUX_ERR"
        pipeline = "SPOC_PDCSAP"
    elif "KSPSAP_FLUX" in tab.colnames:
        flux_col, err_col = "KSPSAP_FLUX", "KSPSAP_FLUX_ERR"
        pipeline = "QLP_KSPSAP"
    else:
        flux_col, err_col = "SAP_FLUX", "SAP_FLUX_ERR"
        pipeline = "SAP"
    good = (np.isfinite(tab["TIME"]) & np.isfinite(tab[flux_col]) &
            np.isfinite(tab[err_col]))
    crowdsap = float(tab.meta.get("CROWDSAP", np.nan))
    return pd.DataFrame({
        "target": target,
        "sector": int(sector),
        "t_btjd": np.asarray(tab["TIME"][good], dtype="float64"),
        "flux": np.asarray(tab[flux_col][good], dtype="float64"),
        "flux_err": np.asarray(tab[err_col][good], dtype="float64"),
        "crowdsap": crowdsap,
    }), pipeline


def main():
    import lightkurve as lk
    cat = pd.read_csv(os.path.join(BUNDLE, "catalog", "master_catalog.csv"))
    hot = cat[(cat.tier == "Tier_C") & cat.ra.notna() & cat.dec.notna() &
              (cat.lum <= 30000)].copy()
    # Guarantee the six previous hot targets are included, then fill to 25.
    prev = cat[cat.target.isin(PREVIOUS)].copy()
    others = hot[~hot.target.isin(PREVIOUS)].sort_values("target").head(25)
    selected = pd.concat([prev, others], ignore_index=True).drop_duplicates("target").head(25)
    print("selected hot targets", len(selected), flush=True)
    for _, r in selected.iterrows():
        target = str(r.target)
        coord = SkyCoord(ra=float(r.ra), dec=float(r.dec), unit="deg", frame="icrs")
        try:
            search = lk.search_lightcurve(coord, mission="TESS", radius=0.01)
        except Exception as ex:
            audit(target, "search_error", 0, str(ex)[:160])
            continue
        if len(search) == 0:
            audit(target, "no_sector", 0, "No TESS product")
            continue
        table = search.table
        frames, pipelines = [], []
        for i in range(len(table)):
            uri = str(table["dataURI"][i])
            fname = str(table["productFilename"][i])
            try:
                expected = int(table["size"][i])
            except Exception:
                expected = 1
            dest = os.path.join(FITS, fname)
            if not fetch(uri, expected, dest):
                audit(target, "download_error", 0, "truncated " + fname, BASE + uri)
                continue
            m = re.search(r"s(\d{4})", fname)
            sector = int(m.group(1)) if m else i + 1
            try:
                fr, pipe = read_lc(dest, target, sector)
            except Exception as ex:
                audit(target, "read_error", 0, str(ex)[:160], dest)
                continue
            if len(fr) < 100:
                continue
            fr["_pipe"] = pipe
            frames.append(fr)
            pipelines.append(pipe)
        if not frames:
            audit(target, "no_usable_lc", 0, "No usable SPOC or QLP light curve")
            continue
        df = pd.concat(frames, ignore_index=True)
        # Duplicate sectors are rare.  Keep the pipeline with the lowest
        # preference rank for each sector, then emit only the required columns.
        prefer = {"SPOC_PDCSAP": 0, "QLP_KSPSAP": 1, "SAP": 2}
        df["_rank"] = df["_pipe"].map(prefer)
        # Keep every cadence.  If two pipelines cover the same sector, keep
        # only the higher-preference product for that whole sector.
        best_rank = df.groupby("sector")["_rank"].transform("min")
        df = df[df["_rank"] == best_rank]
        df[["target", "sector", "t_btjd", "flux", "flux_err", "crowdsap"]].sort_values(
            ["sector", "t_btjd"]).to_parquet(
            os.path.join(OUT, target + ".parquet"), index=False)
        audit(target, "ok", df["sector"].nunique(),
              "pipelines=%s; crowdsap_pass=%d" %
              (sorted(set(pipelines)), int((df["crowdsap"] >= 0.80).sum())),
              "TESS search by SkyCoord radius 0.01 deg")
        print(target, "sectors", df["sector"].nunique(), "rows", len(df), flush=True)
    with open(os.path.join(HERE, "tess_fetch_audit.json"), "w", encoding="utf-8") as f:
        json.dump(AUDIT, f, indent=2)
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
