"""Fast cool-lightcurve assembler: bounded ZTF fetches, guaranteed cached base."""
import io, json, os, time
from concurrent.futures import ThreadPoolExecutor, as_completed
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
os.makedirs(OUT, exist_ok=True)
PALOMAR = EarthLocation(lat=33.3563 * u.deg, lon=-116.8650 * u.deg, height=1712 * u.m)
TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
API = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
AUDIT = []


def bjd(hjd, ra, dec):
    sc = SkyCoord(ra=ra, dec=dec, unit="deg", frame="icrs")
    t = Time(np.asarray(hjd, float), format="jd", scale="utc", location=PALOMAR)
    return (t + (t.light_travel_time(sc, "barycentric") -
                 t.light_travel_time(sc, "heliocentric"))).tdb.jd


def audit(item, status, rows, note, url=""):
    AUDIT.append({"item": item, "url": url, "status": status, "rows": int(rows),
                  "note": note, "utc": datetime.now(timezone.utc).isoformat()})


def load_base():
    frames = []
    p = os.path.join(ROOT, "data", "raw", "hrivnak_vizier", "table3.raw")
    df = pd.read_csv(p, sep="\t", comment="#", skiprows=[1], dtype=str)
    df = df[df.columns[:7]]
    df.columns = ["target", "hjd_V", "V", "hjd_Rc", "Rc", "hjd_B", "B"]
    df["target"] = df["target"].str.strip().str.replace(" ", "", regex=False)
    for band, hc, mc in [("V", "hjd_V", "V"), ("Rc", "hjd_Rc", "Rc"), ("B", "hjd_B", "B")]:
        sub = df[[hc, mc]].dropna()
        h = pd.to_numeric(sub[hc], errors="coerce").to_numpy() + 2400000.0
        m = pd.to_numeric(sub[mc], errors="coerce").to_numpy()
        g = np.isfinite(h) & np.isfinite(m)
        target_values = df["target"].iloc[sub.index[g]].astype(str).to_numpy()
        tb = np.full(g.sum(), np.nan, dtype="float64")
        for name in np.unique(target_values):
            idx = target_values == name
            coords = cat_lookup.get(name)
            if coords is not None:
                tb[idx] = bjd(h[g][idx], coords[0], coords[1])
        g2 = np.isfinite(tb)
        frames.append(pd.DataFrame({"target": df["target"].iloc[sub.index[g]].values,
                                    "t_bjd_tdb": tb, "mag": m[g],
                                    "err": np.full(g.sum(), 0.015), "band": band,
                                    "source": "Hrivnak_VizieR_J_ApJ_939_32_table3"}))
    audit("hrivnak_table3", "ok", sum(len(f) for f in frames), "HJD->BJD(TDB)")
    d = os.path.join(ROOT, "data", "raw", "asassn_sp2")
    for f in sorted(os.listdir(d)):
        if not f.endswith(".csv"):
            continue
        x = pd.read_csv(os.path.join(d, f))
        e = pd.to_numeric(x.mag_err, errors="coerce").to_numpy()
        m = pd.to_numeric(x.mag, errors="coerce").to_numpy()
        jd = pd.to_numeric(x.jd, errors="coerce").to_numpy()
        g = (e > 0) & (e < 1) & np.isfinite(m) & np.isfinite(jd)
        band = x.phot_filter.astype(str).to_numpy()[g]
        band = np.where(band == "V", "SP2_V", np.where(band == "g", "SP2_g", band))
        target = f[:-4]
        row = cat_lookup.get(target) if "cat_lookup" in globals() else None
        if row is not None and np.isfinite(row[0]) and np.isfinite(row[1]):
            tb = bjd(jd[g], row[0], row[1])
        else:
            tb = jd[g]
        frames.append(pd.DataFrame({"target": target, "t_bjd_tdb": tb, "mag": m[g],
                                    "err": e[g], "band": band,
                                    "source": "ASAS-SN_SkyPatrol_v2"}))
    z = os.path.join(os.path.dirname(ROOT), "GATE1_HANDOFF_1_1", "data", "raw", "ztf_gate1")
    for f in sorted(os.listdir(z)):
        if not f.endswith(".npz"):
            continue
        q = np.load(os.path.join(z, f), allow_pickle=True)
        g = (q["e"] > 0) & (q["e"] < 1) & np.isfinite(q["t"]) & np.isfinite(q["y"])
        frames.append(pd.DataFrame({"target": f[:-4], "t_bjd_tdb": q["t"][g],
                                    "mag": q["y"][g], "err": q["e"][g],
                                    "band": q["band"][g],
                                    "source": "ZTF_DR24_archived_v1"}))
    return pd.concat(frames, ignore_index=True)


def fetch_one(args):
    target, ra, dec = args
    try:
        q = ("SELECT TOP 200 oid,ra,dec,fid,nobs FROM ztf.ztf_objects_dr24 "
             "WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.6f,%.6f,0.000556))=1 "
             "AND nobs>=50 ORDER BY nobs DESC" % (ra, dec))
        txt = requests.get(TAP, params={"REQUEST": "doQuery", "LANG": "ADQL",
                                        "FORMAT": "csv", "QUERY": q}, timeout=30).text
        objs = pd.read_csv(io.StringIO(txt))
        if objs.empty:
            return target, None, "empty objects"
        sep = np.hypot((objs.ra - ra) * np.cos(np.deg2rad(dec)), objs.dec - dec) * 3600
        objs = objs[sep <= 2.0]
        frames = []
        for oid in objs.oid.astype(int).unique()[:6]:
            try:
                txt = requests.get(API, params={"ID": str(oid), "FORMAT": "csv",
                                                "BAD_CATFLAGS_MASK": 65535}, timeout=45).text
                d = pd.read_csv(io.StringIO(txt))
                d = d[d.catflags == 0]
                if d.empty:
                    continue
                t = bjd(d.hjd.to_numpy(float), ra, dec)
                m, e = d.mag.to_numpy(float), d.magerr.to_numpy(float)
                g = (e > 0) & (e < 1) & np.isfinite(m) & np.isfinite(t)
                frames.append(pd.DataFrame({"target": target, "t_bjd_tdb": t[g],
                                            "mag": m[g], "err": e[g],
                                            "band": d.filtercode.astype(str).to_numpy()[g],
                                            "source": "ZTF_DR24_IRSA_TAP"}))
            except Exception:
                continue
        if not frames:
            return target, None, "no usable LC"
        return target, pd.concat(frames, ignore_index=True), "ok"
    except Exception as ex:
        return target, None, str(ex)[:100]


def main():
    global cat_lookup
    cat = pd.read_csv(os.path.join(BUNDLE, "catalog", "master_catalog.csv"))
    # Resolve missing coordinates for cached ASAS-SN targets through CDS
    # Sesame.  This is archival metadata only, not a modeling operation.
    lc_names = set(os.path.splitext(f)[0] for f in os.listdir(
        os.path.join(ROOT, "data", "raw", "asassn_sp2")) if f.endswith(".csv"))
    lc_names.update(["AFGL2688", "IRASZ02229+6208"])
    # Sesame occasionally omits a resolved coordinate from a transient
    # response.  This coordinate is the same SIMBAD object returned for the
    # exact ASAS-SN target name and is used only for the time-system conversion.
    coordinate_overrides = {
        "IRAS05341+0852": (84.22937962, 8.90240453),
    }
    for name in sorted(lc_names):
        hit = cat.index[cat.target.astype(str).eq(name)]
        if len(hit) and pd.notna(cat.loc[hit[0], "ra"]) and pd.notna(cat.loc[hit[0], "dec"]):
            continue
        query = name.replace("IRAS", "IRAS ", 1) if name.startswith("IRAS") else name
        if name in coordinate_overrides:
            ra, dec = coordinate_overrides[name]
            if len(hit):
                cat.loc[hit[0], "ra"] = ra
                cat.loc[hit[0], "dec"] = dec
            else:
                cat.loc[len(cat)] = {
                    "target": name, "ra": ra, "dec": dec, "teff": "",
                    "lum": "", "lum_method": "unknown", "chem": "unknown",
                    "sed_class": "unknown", "rv_tau_flag": "non_RV_Tau",
                    "ruwe": "", "ruwe_tier": "Exclude_L",
                    "ruwe_healpix5_binary": False, "parallax_snr": "",
                    "tier": "unknown",
                }
            continue
        try:
            xml = requests.get(
                "https://cds.unistra.fr/cgi-bin/nph-sesame/-oxp/SNV?" +
                requests.utils.quote(query), timeout=20).text
            import re
            mr = re.search(r"<jradeg>([-+0-9.]+)</jradeg>", xml, re.I)
            md = re.search(r"<jdedeg>([-+0-9.]+)</jdedeg>", xml, re.I)
            if not (mr and md):
                continue
            if len(hit):
                cat.loc[hit[0], "ra"] = float(mr.group(1))
                cat.loc[hit[0], "dec"] = float(md.group(1))
            else:
                cat.loc[len(cat)] = {
                    "target": name, "ra": float(mr.group(1)), "dec": float(md.group(1)),
                    "teff": "", "lum": "", "lum_method": "unknown",
                    "chem": "unknown", "sed_class": "unknown",
                    "rv_tau_flag": "non_RV_Tau", "ruwe": "",
                    "ruwe_tier": "Exclude_L", "ruwe_healpix5_binary": False,
                    "parallax_snr": "", "tier": "unknown",
                }
        except Exception:
            continue
    cat.to_csv(os.path.join(BUNDLE, "catalog", "master_catalog.csv"), index=False)
    cat_lookup = {r.target: (float(r.ra), float(r.dec)) for _, r in cat.iterrows()
                  if pd.notna(r.ra) and pd.notna(r.dec)}
    base = load_base()
    have = set(base.target.unique())
    cand = cat[(cat.tier.isin(["Tier_A", "Transition", "Tier_B"])) &
               cat.ra.notna() & cat.dec.notna() & (cat.dec > -28) &
               (~cat.target.isin(have))]
    cand = cand[cand.ruwe_tier.isin(["Gold", "Silver"])].sort_values("lum", ascending=False).head(20)
    args = [(r.target, float(r.ra), float(r.dec)) for _, r in cand.iterrows()]
    frames = [base]
    with ThreadPoolExecutor(max_workers=5) as ex:
        futs = [ex.submit(fetch_one, a) for a in args]
        for fut in as_completed(futs):
            target, df, note = fut.result()
            audit("ztf_" + target, "ok" if df is not None else "miss",
                  0 if df is None else len(df), note, TAP)
            if df is not None and len(df) >= 80:
                frames.append(df)
    all_lc = pd.concat(frames, ignore_index=True)
    all_lc = all_lc[(all_lc.err > 0) & (all_lc.err < 1.0) &
                    np.isfinite(all_lc.t_bjd_tdb) & np.isfinite(all_lc.mag)]
    keep = all_lc.groupby("target").size()
    all_lc = all_lc[all_lc.target.isin(keep[keep >= 80].index)].copy()
    cols = ["target", "t_bjd_tdb", "mag", "err", "band", "source"]
    for old in os.listdir(OUT):
        if old.endswith(".parquet"):
            os.remove(os.path.join(OUT, old))
    for target, g in all_lc.groupby("target"):
        g.sort_values("t_bjd_tdb")[cols].to_parquet(os.path.join(OUT, target + ".parquet"), index=False)
    with open(os.path.join(HERE, "cool_fetch_audit.json"), "w", encoding="utf-8") as f:
        json.dump(AUDIT, f, indent=2)
    print("cool targets", all_lc.target.nunique(), "rows", len(all_lc), flush=True)


if __name__ == "__main__":
    main()
