# 01_ReadCoaddObjects — coadd object magnitude catalogue

Read the LSST coadd **`object`** catalogue for one field on the USDF `dp2_prep`
Butler repo and produce a saved catalogue of objects with magnitudes + errors in
every band, for every magnitude calculator in the schema (PSF, cModel, Kron,
GaaP, Sérsic, aperture, calib, …).

## Files

| File | Role |
|---|---|
| `01_ExtractObjectMagnitudes.ipynb` | Thin driver. Edit only the USER CONFIGURATION cell. |
| `02_XMMLSS_FullScan.ipynb` | Diagnostic sibling: pulls a thin field (XMM-LSS) with **no selection cuts** and reports per-band coverage — the notebook to answer "where is band X?". |
| `libObjectCatalog.py` | Reusable engine: patch selection, schema-only probe, **streaming** flux→mag build, disk-based diagnostics. |

### `object` is a per-tract table

The `object` dataset is dimensioned `{skymap, tract}` — **one table per tract**, not
per patch. The engine iterates over distinct tracts and reads each `object` table
**once** (a tract with no object table, e.g. a thin field like XMM-LSS, is skipped
with a warning). Iterating per patch would re-read and **duplicate** every object
once per patch in its tract. Per-object `patch`/`tract` are still columns in the
output; `find_field_patches` is used only to determine which tracts overlap the
field.

### Heterogeneous per-tract coverage (e.g. a band in only some tracts)

eDP2 object tables can differ **per tract** — a band coadd may exist in one tract
of a field but not another. Two engine features handle this so a band is not
silently lost:

- `probe_object_schema(..., union_patches=patches)` probes the **union** of columns
  across one patch per distinct tract (not just `patches[0]`), so a band present in
  *any* tract is kept.
- `stream_field_catalog` loads each patch with the intersection of its own columns
  (a tract missing a band doesn't error), and reindexes every patch to the full
  output schema (missing bands become NaN). So the catalogue always carries all
  requested bands, with real values where the coadd exists and NaN elsewhere.

## Memory

Built to stay under the 16 GB RSP limit — nothing large is ever fully in RAM:

- **Build**: the catalogue is streamed **one patch at a time** to a Parquet file
  (`stream_field_catalog`); peak memory is a single patch. With `STAGE_IN_TMP`
  (default on) the file is written to a scratch tmp dir and moved to the output at
  the end.
- **Probe**: schema only (the `object.columns` component), no rows loaded.
- **Diagnostics**: histograms are accumulated **batch by batch** from the Parquet
  file; scatter panels are drawn from a bounded random subsample (`MAX_SCATTER`,
  default 200k points). The peek reads only the first row group.
- Fluxes/magnitudes stored as float32 (`DOWNCAST`); RA/Dec kept float64.

## Where to run

USDF RSP (`usdf-rsp.slac.stanford.edu`) with the **LSST** kernel — Butler
credentials are configured automatically there. Requires the LSST Science
Pipelines; it does **not** run on a machine without the stack.

## Usage

1. Open the notebook on the USDF RSP.
2. In the configuration cell set `FIELD` (one of the DDF names, or set
   `FIELD_RADEC` directly) and, if needed, `RADIUS_DEG`, `BANDS`, `PRIMARY_ONLY`.
3. Run all cells.

## Keeping the catalogue small

Three selections in the config cell control the size (the `object` table has
hundreds of flux columns and a long tail of faint noise detections):

- **`CALCULATORS`** — curated list of major estimators (`psf, cModel, kron,
  gaap1p0, sersic`). This excludes the ~30 other `*Flux` columns (all aperture
  radii, all GaaP variants). Set to `None` to keep everything (huge).
- **`PRIMARY_ONLY=True`** — keep only `detect_isPrimary`: drops deblend
  parents+children and patch/tract-overlap duplicates. This is usually the biggest
  reducer; if the column is absent the run warns loudly (counts will be inflated).
- **`EXCLUDE_SKY=True`** — drop `sky_object` empty-sky measurement rows.
- **`APPLY_QUALITY_FLAGS=True`** — reject objects flagged bad on the selection
  band, using the Rubin DP1-recommended base set (`psfFlux_flag`,
  `pixelFlags_saturatedCenter`, `pixelFlags_crCenter`,
  `pixelFlags_interpolatedCenter`, `pixelFlags_bad`, `pixelFlags_sensor_edgeCenter`,
  `invalidPsfFlag`) plus the selection estimator's own failure flag (e.g.
  `i_cModel_flag`). Each is applied only if present in the schema. Source:
  [flag recommendations](https://dp1.lsst.io/products/flags/flag_recommendations.html).
  Override the set with `QUALITY_FLAGS` (list of bare suffixes).
- **`EXTENDEDNESS`** — `"star"` (extendedness 0) or `"galaxy"` (extendedness 1) on
  the selection band; `None` keeps both.
- **`MAG_MIN` / `MAG_MAX`** on `SELECT_BAND`/`SELECT_ALGO` — drops objects outside
  the magnitude range (removes the faint noise tail). Either bound can be `None`.
- **`MAX_MAGERR`** (default 0.2 ≈ S/N 5) on the reference band — removes the huge
  tail of low-S/N / spurious faint detections that dominate deep coadds. This is
  the key cut for realistic counts. `None` to disable.
- **`RADIUS_DEG`** — applied per object: only objects within this radius of the
  field centre are kept, not the full area of every overlapping patch.
- **`KEEP_FLUXES=False`** (default) writes only `_mag` / `_magErr`.

The build logs **attrition** at each stage (loaded → primary → non-sky →
in-radius → mag → S/N) and cell 4b inspects one patch, so you can see exactly
where the count comes from. If the file is still too big, tighten `MAX_MAGERR` or
`MAG_MAX`, shrink `RADIUS_DEG`, or drop bands/estimators.

## Output

`data_objectcat_<FIELD>/objectcat_<FIELD>.parquet`: one row per selected object,
columns `{band}_{estimator}_mag` and `{band}_{estimator}_magErr` for every band
and kept estimator, plus `objectId`, `coord_ra`, `coord_dec`, `tract`, `patch`
(raw fluxes too if `KEEP_FLUXES=True`; `.csv` too if `WRITE_CSV=True`).
Diagnostic figures in `figs_objectcat_<FIELD>/`.

Magnitudes are AB. For **psf** and **cModel** the catalogue's own
`<band>_psfMag` / `<band>_cModelMag` (and `MagErr`) are used directly, and the
magnitude / S-N cut acts on them (default `i_cModelMag`). Kron/GaaP have no
catalogue Mag column, so they are converted from the nanojansky flux via
`m = -2.5*log10(f_nJy) + 31.4` (same zeropoint as `scisql_nanojanskyToAbMag`). Each
band's **`<band>_inputCount`** (number of input visits/images) is included.

See [`../../../docs/2026-07-20-code-review-vs-lsst-docs.md`](../../../docs/2026-07-20-code-review-vs-lsst-docs.md)
for the full documentation-grounded review.

Design: [`../../../docs/2026-07-16-coadd-object-magnitude-catalog-design.md`](../../../docs/2026-07-16-coadd-object-magnitude-catalog-design.md).
