"""ZTF DR24 retrieval: per-band oids within 2 arcsec, retry/backoff, exact BJD TDB."""
import io, time, requests, pandas as pd
import numpy as np
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
import astropy.units as u
from astropy.utils import iers
iers.conf.auto_download = False
# ZTF is at Palomar; the barycentric correction is insensitive to the exact site to <1 ms.
PALOMAR = EarthLocation(lat=33.3563*u.deg, lon=-116.8650*u.deg, height=1712*u.m)

TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
API = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
CIRCLE_RADIUS_DEG = 2.0 / 3600.0   # 2 arcsec, as specified in cuts_v3.yaml


def get_with_retry(url, params, tries=5, timeout=240):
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


def _bjd_tdb(hjd, ra, dec):
    """Exact HJD -> BJD(TDB) using the barycentric-minus-heliocentric light-time."""
    sc = SkyCoord(ra=ra, dec=dec, unit="deg", frame="icrs")
    t = Time(hjd, format="jd", scale="utc", location=PALOMAR)
    ltt_bary = t.light_travel_time(sc, kind="barycentric")
    ltt_helio = t.light_travel_time(sc, kind="heliocentric")
    return (t + (ltt_bary - ltt_helio)).tdb.jd


def fetch_ztf_all_bands(ra, dec, radius_deg=CIRCLE_RADIUS_DEG, min_nobs=50):
    """Return ZTF g,r,i light curve within 2 arcsec on exact BJD TDB."""
    q = ("SELECT TOP 100 oid, ra, dec, fid, nobs FROM ztf.ztf_objects_dr24 "
         "WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.6f,%.6f,%.6f))=1 "
         "AND nobs >= %d ORDER BY fid, nobs DESC" % (ra, dec, radius_deg, min_nobs))
    txt = get_with_retry(TAP, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q})
    objs = pd.read_csv(io.StringIO(txt))
    if len(objs) == 0:
        # fall back to 1 arcmin with an explicit separation filter, still 2 arcsec on sky
        q = ("SELECT TOP 200 oid, ra, dec, fid, nobs FROM ztf.ztf_objects_dr24 "
             "WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.6f,%.6f,0.01667))=1 "
             "AND nobs >= %d ORDER BY fid, nobs DESC" % (ra, dec, min_nobs))
        txt = get_with_retry(TAP, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q})
        objs = pd.read_csv(io.StringIO(txt))
        sep = np.hypot((objs["ra"]-ra)*np.cos(np.deg2rad(dec)), objs["dec"]-dec) * 3600.0
        objs = objs[sep <= 2.0]
    # one object per filter id, the one with most epochs
    objs = objs.sort_values("nobs", ascending=False).drop_duplicates("fid")
    frames = []
    used_oids = []
    for _, row in objs.iterrows():
        oid = int(row["oid"])
        try:
            t = get_with_retry(API, {"ID": str(oid), "FORMAT": "csv",
                                     "BAD_CATFLAGS_MASK": 65535}, tries=5)
            df = pd.read_csv(io.StringIO(t))
            df = df[df["catflags"] == 0]
            if len(df) == 0:
                continue
            frames.append(df)
            used_oids.append(oid)
        except Exception:
            continue
    if not frames:
        return None
    df = pd.concat(frames, ignore_index=True)
    hjd = df["hjd"].values.astype(float)
    bjd = _bjd_tdb(hjd, ra, dec)
    return {
        "t": bjd,
        "y": df["mag"].values.astype(float),
        "e": df["magerr"].values.astype(float),
        "band": df["filtercode"].astype(str).values,
        "oids": used_oids,
        "n_oids_used": len(frames),
        "radius_arcsec": 2.0,
        "time_scale": "tdb",
        "conversion": "exact astropy barycentric-minus-heliocentric light-time: BJD_TDB = HJD + (LTT_bary - LTT_helio)",
    }
