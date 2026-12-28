# Data layout and sources

All archival inputs are frozen and integrity-checked against [`SHA256SUMS`](SHA256SUMS).

## Contents

- `bundle/kaggle_bundle/`: extracted copy of the `postagb-q1-data.zip` input bundle (24 files; SHA-256 of the original archive recorded in [`../docs/PROVENANCE.md`](../docs/PROVENANCE.md)):
  - `manifest.json`: bundle build metadata, target/band counts, fetch audit, and per-member SHA-256 digests.
  - `catalog/master_catalog.csv`: 422-row target catalog compiled from the literature sources below.
  - `config/cuts_v3.yaml`, `config/priors_v3.yaml`: frozen selection cuts and model priors (mirrored in [`../config/`](../config/)).
  - `lightcurves_cool/`: 12 cool post-AGB multi-band light curves in Apache Parquet format (`AFGL2688` and 11 `IRAS` targets).
  - `lightcurves_tess/`: 7 cached hot post-AGB TESS light curves in Parquet format (`BD+13_2491` and 6 `IRAS` targets).
  - `asassn_ml/README.txt`: note explaining why ASAS-SN ML saturated-star CSVs are absent (sky-patrol form gated by reCAPTCHA).
- `raw/`: raw local archive pulls used during bundle preparation and pilot checks:
  - `asassn_sp2/`: 8 ASAS-SN Sky Patrol v2 CSVs.
  - `hrivnak_vizier/table3.raw`: raw Hrivnak et al. VizieR photometry table.
  - `hrivnak2010_vizier/afgl2688_table5.raw`: lobe-resolved photometry of AFGL 2688 (Hrivnak et al. 2010).
  - `aavso_rsct/rsct_visual_3day.csv`: three-day medians of the AAVSO visual observations of R Sct, 1970-2021 (made by `scripts/r2_rsct_prepare.py`).
  - `ztf_id_test.csv`: ZTF DR24 object/ID query table.
- `literature/spec_teff_hrivnak2022.csv`: spectroscopic temperatures compiled by Hrivnak et al. (2022).

## Rebuilding the zipped bundle

To pack `bundle/kaggle_bundle/` back into `postagb-q1-data.zip` for external runners:

```bash
python scripts/make_data_bundle.py
```

## Sources and citations

- Hrivnak et al. optical photometry (VizieR `J/ApJ/901/9`, `J/AJ/162/248`, `J/ApJ/939/32`, `J/AJ/167/30`, `J/ApJ/805/78`, `J/ApJ/709/1042`)
- AAVSO International Database (visual observations of R Sct, contributed by observers worldwide)
- Zwicky Transient Facility DR24 (`zg`, `zr`, `zi`) via IRSA TAP / light-curve service
- ASAS-SN Sky Patrol v2 (`V`, `g`)
- *Gaia* DR3 (astrometry / RUWE) and Kluska et al. (2022, VizieR `J/A+A/658/A36`) SED classifications
- *TESS* SPOC and QLP light curves via MAST
