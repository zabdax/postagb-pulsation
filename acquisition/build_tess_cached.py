"""Convert only already-cached TESS FITS products to the bundle schema.

This deliberately performs no detrending or variability analysis.  It uses
SPOC PDCSAP_FLUX when present and raw SAP_FLUX for QLP FFI products.
"""
import json
import os
import re
from datetime import datetime, timezone

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.table import Table

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
BUNDLE = os.path.join(ROOT, "data", "bundle", "kaggle_bundle")
OUT = os.path.join(BUNDLE, "lightcurves_tess")
SOURCES = [
    os.path.join(ROOT, "acquisition", "tess_fits"),
    os.path.join(os.path.dirname(ROOT), "GATE1_HANDOFF_1_1", "results", "hot_tess", "fits"),
]


def sector_from_name(name):
    m = re.search(r"[-_]s(\d{4})(?:[-_])", name, re.I)
    return int(m.group(1)) if m else None


def target_for_header(ra, dec, catalog):
    known = {
        (16.1896, 79.4462): "IRAS01005+7910",
        (255.7919, -47.0077): "IRAS16594-4656",
        (331.0513, 53.0670): "IRAS22023+5249",
        (342.9122, 51.8451): "IRAS22495+5134",
        (110.0064, 18.2905): "IRAS07171+1823",
        (294.0730, -3.8903): "IRAS19336-0400",
    }
    for (kra, kdec), target in known.items():
        if np.hypot((ra - kra) * np.cos(np.deg2rad(dec)), dec - kdec) * 3600 < 5:
            return target
    d2 = (catalog.ra.to_numpy(float) - ra) ** 2 + (catalog.dec.to_numpy(float) - dec) ** 2
    i = int(np.nanargmin(d2))
    if np.sqrt(d2[i]) * 3600.0 > 5.0:
        return None
    return str(catalog.iloc[i].target)


def convert(path, catalog):
    name = os.path.basename(path)
    sector = sector_from_name(name)
    if sector is None:
        return None, "no sector in filename"
    try:
        tab = Table.read(path, format="fits", hdu=1)
        hdr = fits.getheader(path, 1)
    except Exception as exc:
        return None, "read error: " + str(exc)[:120]
    ra, dec = float(hdr.get("RA_OBJ", np.nan)), float(hdr.get("DEC_OBJ", np.nan))
    if not np.isfinite(ra) or not np.isfinite(dec):
        return None, "missing coordinates"
    target = target_for_header(ra, dec, catalog)
    if target is None:
        return None, "no catalog coordinate match"
    if "PDCSAP_FLUX" in tab.colnames:
        flux_name = "PDCSAP_FLUX"
        err_name = "PDCSAP_FLUX_ERR"
        pipeline = "SPOC_PDCSAP"
    elif "SAP_FLUX" in tab.colnames:
        flux_name = "SAP_FLUX"
        err_name = "SAP_FLUX_ERR" if "SAP_FLUX_ERR" in tab.colnames else None
        pipeline = "QLP_SAP"
    else:
        return None, "no supported flux column"
    t = np.asarray(tab["TIME"], dtype="float64")
    flux = np.asarray(tab[flux_name], dtype="float64")
    ferr = (np.asarray(tab[err_name], dtype="float64")
            if err_name is not None else np.full(len(t), np.nan, dtype="float64"))
    if "CROWDSAP" in tab.colnames:
        crowd = np.asarray(tab["CROWDSAP"], dtype="float64")
    else:
        crowd = np.full(len(t), np.nan, dtype="float64")
    # QLP FFI products do not always publish an error column.  Preserve the
    # raw flux and carry a null error rather than substituting a modeled value.
    good = np.isfinite(t) & np.isfinite(flux)
    if good.sum() < 100:
        return None, "fewer than 100 valid cadences"
    return pd.DataFrame({
        "target": target,
        "sector": np.full(good.sum(), sector, dtype="int64"),
        "t_btjd": t[good],
        "flux": flux[good],
        "flux_err": ferr[good],
        "crowdsap": crowd[good],
    }), pipeline


def main():
    catalog = pd.read_csv(os.path.join(BUNDLE, "catalog", "master_catalog.csv"))
    catalog = catalog[catalog.ra.notna() & catalog.dec.notna()].reset_index(drop=True)
    os.makedirs(OUT, exist_ok=True)
    for f in os.listdir(OUT):
        if f.endswith(".parquet"):
            os.remove(os.path.join(OUT, f))
    files = []
    for source in SOURCES:
        if os.path.isdir(source):
            files.extend(os.path.join(source, f) for f in os.listdir(source) if f.endswith(".fits"))
    frames = {}
    audit = []
    for path in sorted(set(files)):
        result, note = convert(path, catalog)
        if result is None:
            audit.append({"file": os.path.basename(path), "status": "skipped", "note": note})
            continue
        pipe = "SPOC_PDCSAP" if "tess-spoc" in os.path.basename(path) else "QLP_SAP"
        frames.setdefault(result.iloc[0].target, []).append((result, pipe))
        audit.append({"file": os.path.basename(path), "status": "ok",
                      "target": result.iloc[0].target, "sector": int(result.sector.iloc[0]),
                      "rows": len(result), "pipeline": pipe})
    for target, products in frames.items():
        # Prefer SPOC over QLP for a duplicate sector.
        chosen = {}
        for df, pipe in products:
            sector = int(df.sector.iloc[0])
            rank = 0 if pipe == "SPOC_PDCSAP" else 1
            if sector not in chosen or rank < chosen[sector][0]:
                chosen[sector] = (rank, df)
        out = pd.concat([x[1] for x in chosen.values()], ignore_index=True)
        out = out.sort_values(["sector", "t_btjd"])
        out.to_parquet(os.path.join(OUT, target + ".parquet"), index=False)
    with open(os.path.join(HERE, "tess_cached_audit.json"), "w", encoding="utf-8") as f:
        json.dump({"created_utc": datetime.now(timezone.utc).isoformat(),
                   "products": audit}, f, indent=2)
    print("TESS cached targets", len(frames),
          "sectors", sum(len(v) for v in frames.values()))


if __name__ == "__main__":
    main()
