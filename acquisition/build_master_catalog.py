"""Build the 6-axis master catalog for the Kaggle bundle.

Only lightweight archive fetches are performed.  No dynesty, celerite2, WWZ,
injection recovery, detrending, sigma clipping, or band-mean subtraction runs.
"""
import csv, hashlib, html, io, json, os, re, time
from datetime import datetime, timezone

import numpy as np
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RAW = os.path.join(HERE, "raw_fetches")
os.makedirs(RAW, exist_ok=True)

VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source="
SOURCES = {
    "hrivnak7": "J/ApJ/901/9/table1",
    "hrivnak9": "J/ApJ/939/32/table1",
    "hrivnak8": "J/AJ/161/276",
    "hrivnak10": "J/AJ/168/172",
    "oudmaijer": "J/MNRAS/516/L61/post-agb",
    "gonzalez": "J/A+A/688/A209/tablea1",
    "kluska": "J/A+A/658/A36/table1",
    "torun": "J/A+A/469/799/catalog",
    "ruwe_healpix5": "J/A+A/688/A1/table1",
}

AUDIT = []


def log_fetch(name, url, status, size, rows, note=""):
    AUDIT.append({"source": name, "url": url, "status": status,
                  "bytes": int(size), "rows": int(rows), "note": note,
                  "fetched_utc": datetime.now(timezone.utc).isoformat()})


def fetch_text(name, url):
    last = None
    for k in range(4):
        try:
            r = requests.get(url, timeout=180)
            r.raise_for_status()
            return r.text, r.status_code, len(r.content)
        except Exception as ex:
            last = ex
            time.sleep(2 ** k)
    raise last


def parse_asu(text):
    lines = text.splitlines()
    comment = [l for l in lines if l.startswith("#")]
    data = [l for l in lines if l and not l.startswith("#")]
    if not data:
        err = next((l for l in comment if "Error=" in l), "no data")
        return [], [], err
    header = data[0].split("\t")
    units = data[1].split("\t") if len(data) > 1 else []
    rows = []
    for line in data[3:]:
        parts = line.split("\t")
        row = {header[i]: (parts[i] if i < len(parts) else "") for i in range(len(header))}
        rows.append(row)
    return header, rows, ""


def num(x):
    try:
        if x is None or str(x).strip() in ("", "?", "—", "-"):
            return np.nan
        return float(str(x).replace("~", "").strip())
    except Exception:
        return np.nan


def norm_name(x):
    s = html.unescape(str(x or "")).replace("\xa0", " ")
    s = s.replace("IRAS F", "IRAS").replace("IRAS ", "IRAS")
    s = re.sub(r"\s+", "", s)
    s = s.replace("(", "").replace(")", "")
    return s.strip()


def safe_target(x):
    s = html.unescape(str(x or "")).replace("\xa0", " ").strip()
    m = re.search(r"(?:IRAS\s*F?|F)(\d{5}[\+\-]\d{4})", s, re.I)
    if m:
        return "IRAS" + m.group(1)
    m = re.search(r"(?:IRAS\s*)?(\d{4}[\+\-]\d{4})", s, re.I)
    if m:
        return "IRAS" + m.group(1)
    s = re.sub(r"[^A-Za-z0-9+\-.]", "_", s).strip("_")
    return s or "UNKNOWN"


def parse_hillwig():
    path = os.path.join(HERE, "hillwig_table2_raw.json")
    with open(path, encoding="utf-8") as f:
        d = json.load(f)
    rows = d["rows"][1:]
    out = []
    for c in rows:
        if len(c) < 6 or not c[0].strip():
            continue
        out.append({"GaiaDR3": c[0].strip(), "SIMBAD": c[1].strip(),
                    "SpType": c[2].strip(), "logTeff": c[3].strip(),
                    "Lum": c[4].strip(), "Radius": c[5].strip()})
    log_fetch("hillwig_table2", "https://arxiv.org/html/2609.17830v1",
              200, os.path.getsize(path), len(out),
              "Parsed from HTML Table 2, caption absent in markup")
    return out


def fetch_all():
    parsed = {}
    for name, source in SOURCES.items():
        url = VIZ + source + "&-out.max=unlimited"
        try:
            text, status, size = fetch_text(name, url)
        except Exception as ex:
            log_fetch(name, url, "ERROR", 0, 0, str(ex)[:200])
            parsed[name] = ([], [])
            continue
        header, rows, err = parse_asu(text)
        with open(os.path.join(RAW, name + ".tsv"), "w", encoding="utf-8") as f:
            f.write(text)
        log_fetch(name, url, status, size, len(rows),
                  err if err else "columns=" + str(len(header)))
        parsed[name] = (header, rows)
    parsed["hillwig"] = ([], parse_hillwig())
    return parsed


def get_records(parsed):
    rec = {}

    def put(name, **kw):
        key = safe_target(name)
        if key == "UNKNOWN":
            return None
        if key not in rec:
            rec[key] = {"target": key, "aliases": set(), "ra": np.nan, "dec": np.nan,
                        "teff": np.nan, "lum": np.nan, "lum_method": "unknown",
                        "chem": "unknown", "sed_class": "unknown",
                        "rv_tau_flag": "non_RV_Tau", "ruwe": np.nan,
                        "ruwe_tier": "Exclude_L", "ruwe_healpix5_binary": False,
                        "parallax_snr": np.nan, "radius": np.nan, "tier": "unknown",
                        "sources": set()}
        r = rec[key]
        r["aliases"].add(norm_name(name))
        r["sources"].add(kw.pop("_source", "unknown"))
        helper = {"logt", "plx", "eplx", "sed", "gm", "sp"}
        kw = {k: v for k, v in kw.items() if k not in helper}
        for k, v in kw.items():
            if v is None or v == "":
                continue
            if k in ("teff", "lum", "ruwe", "parallax_snr", "radius"):
                vv = num(v)
                if np.isfinite(vv):
                    r[k] = vv
            elif k == "ra":
                vv = num(v)
                if np.isfinite(vv) and not np.isfinite(r["ra"]):
                    r["ra"] = vv
            elif k == "dec":
                vv = num(v)
                if np.isfinite(vv) and not np.isfinite(r["dec"]):
                    r["dec"] = vv
            else:
                if r[k] in ("unknown", "") or r[k] is False:
                    r[k] = v
        return r

    for src, table in [("hrivnak7", parsed["hrivnak7"][1]),
                       ("hrivnak9", parsed["hrivnak9"][1])]:
        for row in table:
            name = row.get("IRAS") or row.get("Name") or ""
            put(name, _source=src, ra=row.get("RAJ2000", ""),
                dec=row.get("DEJ2000", ""),
                chem="C-rich" if "C" in str(row.get("S06", "")) else "unknown")

    for row in parsed["oudmaijer"][1]:
        name = row.get("SIMBAD") or row.get("GaiaDR3") or ""
        rr = put(name, _source="oudmaijer", ra=row.get("RAJ2000", ""),
                 dec=row.get("DEJ2000", ""), logt=row.get("logTeff", ""),
                 ruwe=row.get("RUWE", ""), plx=row.get("plx", ""),
                 eplx=row.get("e_plx", ""), lum=row.get("Lum", ""),
                 sed=row.get("CatV", ""))
        if rr is not None:
            lt = num(row.get("logTeff", ""))
            if np.isfinite(lt):
                rr["_logTeff"] = lt
            p, ep = num(row.get("plx", "")), num(row.get("e_plx", ""))
            if np.isfinite(p) and np.isfinite(ep) and ep > 0:
                rr["parallax_snr"] = p / ep
            sed = str(row.get("CatV", "")).lower()
            if "d" in sed:
                rr["sed_class"] = "disc"
            elif "s" in sed:
                rr["sed_class"] = "shell"

    for row in parsed["gonzalez"][1]:
        name = row.get("SimbadName") or row.get("Star") or ""
        rr = put(name, _source="gonzalez", ra=row.get("RA_ICRS", ""),
                 dec=row.get("DE_ICRS", ""), gm=row.get("Gmag", ""))
        if rr is not None:
            rr["_Gmag"] = num(row.get("Gmag", ""))

    for row in parsed["kluska"][1]:
        name = row.get("IRAS") or row.get("Name") or ""
        rr = put(name, _source="kluska", ra=row.get("RAJ2000", ""),
                 dec=row.get("DEJ2000", ""), teff=row.get("Teff", ""),
                 sed=row.get("Cat", ""))
        if rr is not None:
            cat = str(row.get("Cat", "")).lower()
            if "d" in cat or "transition" in cat:
                rr["sed_class"] = "disc"
            elif "s" in cat:
                rr["sed_class"] = "shell"

    for row in parsed["torun"][1]:
        name = row.get("IRAS") or row.get("OName") or ""
        cls = str(row.get("Class", ""))
        rr = put(name, _source="torun", ra=row.get("RAJ2000", ""),
                 dec=row.get("DEJ2000", ""), sp=row.get("SpType", ""))
        if rr is not None:
            if "RV" in cls.upper():
                rr["rv_tau_flag"] = "RV_Tau"
            if "C" in cls.upper() or "C" in str(row.get("SpType", "")):
                rr["chem"] = "C-rich"

    gaia_index = {}
    for key, rr in rec.items():
        aliases = rr["aliases"]
        for a in aliases:
            gaia_index[a] = key
    oud_gaia = {}
    for row in parsed["oudmaijer"][1]:
        gid = str(row.get("GaiaDR3", "")).strip()
        if gid and gid != "GaiaDR3":
            oud_gaia[gid] = row
    gaia_to_key = {}
    for gid, orow in oud_gaia.items():
        k = gaia_index.get(norm_name(orow.get("SIMBAD", "")))
        if k:
            gaia_to_key[gid] = k
    for row in parsed["hillwig"][1]:
        gaia = str(row["GaiaDR3"])
        name = row["SIMBAD"] or gaia
        key = gaia_to_key.get(gaia)
        if key is None:
            key = gaia_index.get(norm_name(row["SIMBAD"]))
        if key is None:
            key = safe_target(name)
            if key not in rec:
                rec[key] = {"target": key, "aliases": set(), "ra": np.nan, "dec": np.nan,
                            "teff": np.nan, "lum": np.nan, "lum_method": "unknown",
                            "chem": "unknown", "sed_class": "unknown",
                            "rv_tau_flag": "non_RV_Tau", "ruwe": np.nan,
                            "ruwe_tier": "Exclude_L", "ruwe_healpix5_binary": False,
                            "parallax_snr": np.nan, "radius": np.nan,
                            "sources": set()}
        rr = rec[key]
        rr["aliases"].add(norm_name(row["SIMBAD"]))
        rr["sources"].add("hillwig")
        rr["_GaiaDR3"] = gaia
        og = oud_gaia.get(gaia)
        if og is not None:
            from astropy.coordinates import Angle
            try:
                rr["ra"] = Angle(og["RAJ2000"], unit=u.hourangle).deg
                rr["dec"] = Angle(og["DEJ2000"], unit=u.deg).deg
            except Exception:
                pass
            if not np.isfinite(rr["ruwe"]):
                rr["ruwe"] = num(og.get("RUWE", ""))
            p, ep = num(og.get("plx", "")), num(og.get("e_plx", ""))
            if np.isfinite(p) and np.isfinite(ep) and ep > 0 and not np.isfinite(rr["parallax_snr"]):
                rr["parallax_snr"] = p / ep
        lt = num(row["logTeff"])
        if np.isfinite(lt):
            rr["teff"] = 10 ** lt
            rr["lum_method"] = "Gaia_SED"
        lm = num(row["Lum"])
        if np.isfinite(lm):
            rr["lum"] = lm
            rr["lum_method"] = "Gaia_SED"
        rad = num(row["Radius"])
        if np.isfinite(rad):
            rr["radius"] = rad
    return rec


def fill_axes(rec):
    for rr in rec.values():
        lt = rr.pop("_logTeff", np.nan)
        if np.isfinite(lt) and not np.isfinite(rr["teff"]):
            rr["teff"] = 10 ** lt
        rr.pop("_Gmag", None)
        rr.pop("_GaiaDR3", None)
        if np.isfinite(rr["lum"]) and rr["lum_method"] == "unknown":
            rr["lum_method"] = "Gaia_SED"
        t, l = rr["teff"], rr["lum"]
        if np.isfinite(t) and np.isfinite(l):
            if t >= 10000:
                rr["tier"] = "Tier_C"
            elif t > 8500:
                rr["tier"] = "Warm_A"
            elif t >= 4500:
                if l >= 2500:
                    rr["tier"] = "Tier_A"
                elif l > 1000:
                    rr["tier"] = "Transition"
                else:
                    rr["tier"] = "Tier_B"
        elif np.isfinite(t) and t >= 10000:
            rr["tier"] = "Tier_C"
        else:
            rr["tier"] = "unknown"
        ruwe, snr = rr["ruwe"], rr["parallax_snr"]
        if np.isfinite(ruwe) and np.isfinite(snr):
            if ruwe < 1.4 and snr >= 5:
                rr["ruwe_tier"] = "Gold"
            elif ruwe <= 2.5:
                rr["ruwe_tier"] = "Silver"
            else:
                rr["ruwe_tier"] = "Exclude_L"
        elif np.isfinite(ruwe):
            rr["ruwe_tier"] = "Gold" if ruwe < 1.4 else ("Silver" if ruwe <= 2.5 else "Exclude_L")
        rr["aliases"] = sorted(rr["aliases"])
        rr["sources"] = sorted(rr["sources"])
    return rec


def main():
    parsed = fetch_all()
    rec = fill_axes(get_records(parsed))
    rows = []
    for rr in rec.values():
        if np.isfinite(rr["lum"]) and rr["lum"] > 30000:
            continue
        if np.isfinite(rr["radius"]) and rr["radius"] > 200:
            continue
        rows.append({k: rr[k] for k in ["target", "ra", "dec", "teff", "lum",
                                        "lum_method", "chem", "sed_class",
                                        "rv_tau_flag", "ruwe", "ruwe_tier",
                                        "ruwe_healpix5_binary", "parallax_snr", "tier"]})
    rows = sorted(rows, key=lambda r: r["target"])
    out_dir = os.path.join(ROOT, "data", "bundle", "kaggle_bundle", "catalog")
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, "master_catalog.csv")
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            clean = {}
            for k, v in r.items():
                if isinstance(v, float) and not np.isfinite(v):
                    clean[k] = ""
                else:
                    clean[k] = v
            w.writerow(clean)
    with open(os.path.join(HERE, "fetch_audit.json"), "w", encoding="utf-8") as f:
        json.dump(AUDIT, f, indent=2)
    print("WROTE", out, "rows", len(rows))
    for tier in ["Tier_A", "Transition", "Tier_B", "Warm_A", "Tier_C", "unknown"]:
        print(tier, sum(r["tier"] == tier for r in rows))


if __name__ == "__main__":
    main()
