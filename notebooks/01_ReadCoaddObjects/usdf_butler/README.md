# 01_ReadCoaddObjects — coadd object magnitude catalogue

Read the LSST coadd **`object`** catalogue for one field on the USDF `dp2_prep`
Butler repo and produce a saved catalogue of objects with magnitudes + errors in
every band, for every magnitude calculator in the schema (PSF, cModel, Kron,
GaaP, Sérsic, aperture, calib, …).

## Files

| File | Role |
|---|---|
| `01_ExtractObjectMagnitudes.ipynb` | Thin driver. Edit only the USER CONFIGURATION cell. |
| `libObjectCatalog.py` | Reusable engine: patch selection, schema probe, load, flux→mag, save, diagnostics. |

## Where to run

USDF RSP (`usdf-rsp.slac.stanford.edu`) with the **LSST** kernel — Butler
credentials are configured automatically there. Requires the LSST Science
Pipelines; it does **not** run on a machine without the stack.

## Usage

1. Open the notebook on the USDF RSP.
2. In the configuration cell set `FIELD` (one of the DDF names, or set
   `FIELD_RADEC` directly) and, if needed, `RADIUS_DEG`, `BANDS`, `PRIMARY_ONLY`.
3. Run all cells.

## Output

`data_objectcat_<FIELD>/objectcat_<FIELD>.parquet` (+ `.csv`): one row per object,
columns `{band}_{calculator}_mag` and `{band}_{calculator}_magErr` for every band
and available calculator, plus `objectId`, `coord_ra`, `coord_dec`, `tract`,
`patch`, and the underlying fluxes/flags. Diagnostic figures in
`figs_objectcat_<FIELD>/`.

Magnitudes are AB, converted from the calibrated nanojansky fluxes via
`m = -2.5*log10(f_nJy) + 31.4`.

Design: [`../../../docs/2026-07-16-coadd-object-magnitude-catalog-design.md`](../../../docs/2026-07-16-coadd-object-magnitude-catalog-design.md).
