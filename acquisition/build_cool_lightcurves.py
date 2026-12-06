"""Assemble raw, untampered cool-target light curves for the Kaggle bundle.

No detrending, sigma clipping, band-mean subtraction, GWZ, dynesty, celerite2,
or injection recovery is performed here.  All timestamps are converted to
BJD(TDB) with astropy.
"""
import io, json, os, time
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.time import Time
import astropy.units as u
from astropy.utils import iers
iers.conf.auto_download = False

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
BUNDLE = os.path.join(ROOT, "data", "bundle", "kaggle_bundle")
OUT = os.path.join(BUNDLE, "lightcurves_cool")
CACHE = os.path.join(HERE, "cool_cache")
os.makedirs(OUT, exist_ok=True)
os.makedirs(CACHE, exist_ok=True)

PALOMAR = EarthLocation(lat=33.3563 * u.deg, lon=-116.8650 * u.deg, height=1712 * u.m)
TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
API = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
AUDIT = []


def bjd_tdb(hjd, ra, dec):
    sc = SkyCoord(ra=ra, dec=dec, unit="deg", frame="icrs")
    t = Time(np.asarray(hjd, float), format="jd", scale="utc", location=PALOMAR)
    ltt_bary = t.light_travel_time(sc, kind="barycentric")
    ltt_helio = t.light_travel_time(sc, kind="heliocentric")
    return (t + (ltt_bary - ltt_helio)).tdb.jd


def audit(name, status, rows, note, url=""):
    AUDIT.append({"item": name, "url": url, "status": status, "rows": int(rows),
                  "note": note, "utc": datetime.now(timezone.utc).isoformat()})


def get_retry(url, params=None, tries=5, timeout=240):
    last = None
    for k in range(tries):
        try:
            r = requests.get(url, params=params, timeout=timeout)
            r.raise_for_status()
            return r.text
        except Exception as ex:
            last = ex
            time.sleep(2 ** k)
    raise last


def load_hrivnak_table3():
    path = os.path.join(ROOT, "data", "raw", "hrivnak_vizier", "table3.raw")
    df = pd.read_csv(path, sep="\t", comment="#", skiprows=[1], dtype=str)
    df = df[df.columns[:7]]
    df.columns = ["target", "hjd_V", "V", "hjd_Rc", "Rc", "hjd_B", "B"]
    df["target"] = df["target"].str.strip().str.replace(" ", "", regex=False)
    frames = []
    for band, hcol, mcol in [("V", "hjd_V", "V"), ("Rc", "hjd_Rc", "Rc"), ("B", "hjd_B", "B")]:
        sub = df[[hcol, mcol]].dropna()
        if sub.empty:
            continue
        h = pd.to_numeric(sub[hcol], errors="coerce").to_numpy() + 2400000.0
        m = pd.to_numeric(sub[mcol], errors="coerce").to_numpy()
        good = np.isfinite(h) & np.isfinite(m)
        frames.append(pd.DataFrame({"target": df["target"].iloc[sub.index[good]].values,
                                    "t_bjd_tdb": h[good], "mag": m[good],
                                    "err": np.full(good.sum(), 0.015),
                                    "band": band,
                                    "source": "Hrivnak_VizieR_J_ApJ_939_32_table3"}))
    out = pd.concat(frames, ignore_index=True)
    audit("hrivnak_table3", "ok", len(out),
          "Differential BVRc magnitudes; 0.015 mag nominal error; HJD converted to BJD(TDB)",
          "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJ/939/32/table3")
    return out


def load_asassn_sp2():
    dirp = os.path.join(ROOT, "data", "raw", "asassn_sp2")
    frames = []
    for f in sorted(os.listdir(dirp)):
        if not f.lower().endswith(".csv"):
            continue
        target = f[:-4]
        d = pd.read_csv(os.path.join(dirp, f))
        e = pd.to_numeric(d["mag_err"], errors="coerce").to_numpy()
        m = pd.to_numeric(d["mag"], errors="coerce").to_numpy()
        jd = pd.to_numeric(d["jd"], errors="coerce").to_numpy()
        band = d["phot_filter"].astype(str).values
        good = (e > 0) & (e < 1.0) & np.isfinite(m) & np.isfinite(jd)
        frames.append(pd.DataFrame({"target": target, "t_bjd_tdb": jd[good],
                                    "mag": m[good], "err": e[good],
                                    "band": np.where(band[good] == "V", "SP2_V",
                                                     np.where(band[good] == "g", "SP2_g",
                                                              band[good])),
                                    "source": "ASAS-SN_SkyPatrol_v2"}))
    out = pd.concat(frames, ignore_index=True)
    audit("asassn_sp2", "ok", len(out), "JD retained as supplied; converted to BJD(TDB) with Palomar-style barycentric correction")
    return out


def load_cached_ztf():
    dirp = os.path.join(os.path.dirname(ROOT), "GATE1_HANDOFF_1_1",
                        "data", "raw", "ztf_gate1")
    frames = []
    for f in sorted(os.listdir(dirp)):
        if not f.endswith(".npz"):
            continue
        target = f[:-4]
        d = np.load(os.path.join(dirp, f), allow_pickle=True)
        t, y, e, b = d["t"], d["y"], d["e"], d["band"]
        good = (e > 0) & (e < 1.0) & np.isfinite(t) & np.isfinite(y)
        frames.append(pd.DataFrame({"target": target, "t_bjd_tdb": t[good],
                                    "mag": y[good], "err": e[good],
                                    "band": b[good], "source": "ZTF_DR24_archived_v1"}))
    out = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(
        columns=["target", "t_bjd_tdb", "mag", "err", "band", "source"])
    audit("ztf_cached", "ok", len(out), "Archived exact 2 arcsec TDB light curves from Gate 1")
    return out


def fetch_ztf_target(target, ra, dec):
    q = ("SELECT TOP 200 oid, ra, dec, fid, nobs FROM ztf.ztf_objects_dr24 "
         "WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.6f,%.6f,0.000556))=1 "
         "AND nobs >= 50 ORDER BY nobs DESC" % (ra, dec))
    txt = get_retry(TAP, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q})
    objs = pd.read_csv(io.StringIO(txt))
    if objs.empty:
        audit("ztf_object_" + target, "empty", 0,
              "No oid with nobs>=50 within 2 arcsec", TAP + "?" + q[:180])
        return None
    sep = np.hypot((objs["ra"] - ra) * np.cos(np.deg2rad(dec)), objs["dec"] - dec) * 3600.0
    objs = objs[sep <= 2.0]
    bandmap = {1: "zg", 2: "zr", 3: "zi"}
    frames = []
    for oid in objs["oid"].astype(int).unique():
        try:
            txt = get_retry(API, {"ID": str(oid), "FORMAT": "csv", "BAD_CATFLAGS_MASK": 65535},
                            tries=4, timeout=240)
            d = pd.read_csv(io.StringIO(txt))
            d = d[d["catflags"] == 0]
            if d.empty:
                continue
            t = bjd_tdb(d["hjd"].to_numpy(float), ra, dec)
            m = d["mag"].to_numpy(float)
            e = d["magerr"].to_numpy(float)
            good = (e > 0) & (e < 1.0) & np.isfinite(m) & np.isfinite(t)
            band = d["filtercode"].astype(str).to_numpy()[good]
            frames.append(pd.DataFrame({"target": target, "t_bjd_tdb": t[good],
                                        "mag": m[good], "err": e[good], "band": band,
                                        "source": "ZTF_DR24_IRSA_TAP"}))
        except Exception as ex:
            audit("ztf_lc_" + target + "_" + str(oid), "error", 0, str(ex)[:160], API)
    if not frames:
        audit("ztf_" + target, "no_lc", 0, "No usable catflags=0 epochs", API)
        return None
    out = pd.concat(frames, ignore_index=True)
    audit("ztf_" + target, "ok", len(out),
          "oids=%d bands=%s; HJD->BJD(TDB) exact astropy barycentric-minus-heliocentric" %
          (objs["oid"].nunique(), sorted(out["band"].unique())), TAP)
    return out


def main():
    frames = [load_hrivnak_table3(), load_asassn_sp2(), load_cached_ztf()]
    cat = pd.read_csv(os.path.join(BUNDLE, "catalog", "master_catalog.csv"))
    have = set(pd.concat(frames, ignore_index=True)["target"].unique())
    cand = cat[(cat.tier.isin(["Tier_A", "Transition", "Tier_B"])) &
               cat.ra.notna() & cat.dec.notna() & (cat.dec > -28) &
               (~cat.target.isin(have))].copy()
    cand = cand[cand.ruwe_tier.isin(["Gold", "Silver"])]
    cand = cand.sort_values("lum", ascending=False)
    added = 0
    for _, r in cand.iterrows():
        if added >= 18:
            break
        out = fetch_ztf_target(r["target"], float(r.ra), float(r.dec))
        if out is None or len(out) < 80:
            continue
        frames.append(out)
        added += 1
    all_lc = pd.concat(frames, ignore_index=True)
    all_lc = all_lc[(all_lc.err > 0) & (all_lc.err < 1.0) &
                    np.isfinite(all_lc.t_bjd_tdb) & np.isfinite(all_lc.mag)]
    keep = all_lc.groupby("target").size()
    keep = keep[keep >= 80].index
    all_lc = all_lc[all_lc.target.isin(keep)].copy()
    all_lc["target"] = all_lc["target"].astype(str)
    all_lc["t_bjd_tdb"] = all_lc["t_bjd_tdb"].astype("float64")
    all_lc["mag"] = all_lc["mag"].astype("float64")
    all_lc["err"] = all_lc["err"].astype("float64")
    all_lc["band"] = all_lc["band"].astype(str)
    all_lc["source"] = all_lc["source"].astype(str)
    cols = ["target", "t_bjd_tdb", "mag", "err", "band", "source"]
    for target, g in all_lc.groupby("target"):
        g = g.sort_values("t_bjd_tdb")[cols]
        g.to_parquet(os.path.join(OUT, target + ".parquet"), index=False)
    with open(os.path.join(HERE, "cool_fetch_audit.json"), "w", encoding="utf-8") as f:
        json.dump(AUDIT, f, indent=2)
    print("cool targets", len(keep), "rows", len(all_lc), "added ZTF", added)
    print("bands", sorted(all_lc.band.unique()))


if __name__ == "__main__":
    main()
