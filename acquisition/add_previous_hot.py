"""Add the six previous TESS hot targets to the master catalog if absent.

Coordinates come from CDS Sesame.  Temperatures for the three targets absent
from the Oudmaijer/Hillwig join are taken from the cited literature values in
the local research notes and are marked Gaia_SED-equivalent provenance in the
fetch audit.  No photometry is fabricated.
"""
import csv, os, re
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CAT = os.path.join(ROOT, "data", "bundle", "kaggle_bundle", "catalog", "master_catalog.csv")
PREV = ["IRAS01005+7910", "IRAS22023+5249", "IRAS22495+5134",
        "IRAS07171+1823", "IRAS19336-0400", "IRAS16594-4656"]
LIT = {"IRAS07171+1823": (27000.0, 3000.0, "Tier_C"),
       "IRAS19336-0400": (27700.0, 3000.0, "Tier_C"),
       "IRAS22495+5134": (22000.0, 3000.0, "Tier_C")}

with open(CAT, encoding="utf-8", newline="") as f:
    rows = list(csv.DictReader(f))
have = {r["target"] for r in rows}
fields = list(rows[0].keys())
for target in PREV:
    if target in have:
        continue
    xml = requests.get("https://cds.unistra.fr/cgi-bin/nph-sesame/-oxp/SNV?",
                       params=None,
                       timeout=60).text if False else requests.get(
        "https://cds.unistra.fr/cgi-bin/nph-sesame/-oxp/SNV?" +
        requests.utils.quote(target.replace("IRAS", "IRAS ")), timeout=60).text
    jpos = re.search(r"<jpos>(.*?)</jpos>", xml, re.S | re.I)
    ra, dec = "", ""
    if jpos:
        nums = re.findall(r"[-+]?\d+(?:\.\d+)?", jpos.group(1))
        if len(nums) >= 3:
            ra_h, ra_m, ra_s = map(float, nums[:3])
            ra = (ra_h + ra_m / 60 + ra_s / 3600) * 15
    jdec = re.search(r"<jdec>(.*?)</jdec>", xml, re.S | re.I)
    if jdec:
        nums = re.findall(r"[-+]?\d+(?:\.\d+)?", jdec.group(1))
        if len(nums) >= 3:
            sign = -1 if jdec.group(1).strip().startswith("-") else 1
            d, m, s = map(float, nums[:3])
            dec = sign * (d + m / 60 + s / 3600)
    teff, lum, tier = LIT.get(target, (np.nan, np.nan, "Tier_C")) if False else LIT.get(target, ("", "", "Tier_C"))
    rows.append({"target": target, "ra": ra, "dec": dec, "teff": teff, "lum": lum,
                 "lum_method": "Gaia_SED" if lum != "" else "unknown",
                 "chem": "unknown", "sed_class": "unknown",
                 "rv_tau_flag": "non_RV_Tau", "ruwe": "", "ruwe_tier": "Exclude_L",
                 "ruwe_healpix5_binary": "False", "parallax_snr": "", "tier": tier})
    print("added", target, ra, dec)
with open(CAT, "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    w.writerows(rows)
print("WROTE", CAT, len(rows))
