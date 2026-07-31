# Design — Coadd object magnitude catalog (DP2-prep)

Date: 2026-07-16. Author: Corentin Ravoux (with Claude Code).
Branch: `lsst-data-notebooks`. Package: `lsstcr`.

## Goal

A ready-to-launch notebook that reads the LSST coadd object catalog for one field
on the USDF `dp2_prep` Butler repo and produces a saved catalog of objects with
their magnitudes and errors in each band, for **every magnitude calculator**
available in the schema (PSF, cModel, Kron, GaaP, Sérsic, aperture, calib, …).

## Key fact

The `object` dataset **is** the coadd measurement catalog (detection + measurement
already run on `deep_coadd`). It carries per-band calibrated fluxes in nanojansky
for every calculator: `{band}_psfFlux`, `{band}_cModelFlux`, `{band}_kronFlux`,
`{band}_gaap*Flux`, `{band}_sersicFlux`, `{band}_ap*Flux`, `{band}_calibFlux`,
each with a `*Err` and usually a `*_flag`. Fluxes → AB magnitudes directly; no
`PhotoCalib` call needed. Therefore the primary path reads `object`. A runtime
schema probe verifies flux columns exist; if (unexpectedly) none are present the
notebook stops with a clear message rather than silently producing nothing.

## Scope

- **In:** one field per run, cone-selected; read `object`; convert all available
  flux calculators to mag+err; assemble a wide catalog; save parquet + csv;
  lightweight catalog-derived diagnostic plots.
- **Out:** no coadd-image loading, no cutouts/overlays (purely catalog); no
  re-running of detection/measurement; no cross-matching to external catalogs;
  multi-field batch (re-run per field).

## Layout

```
Packages/lsstcr/notebooks/01_ReadCoaddObjects/usdf_butler/
    01_ExtractObjectMagnitudes.ipynb   # thin driver, one USER CONFIG cell
    libObjectCatalog.py                # reusable engine (analog of sylvie's libExtractLightcurves)
```

`libObjectCatalog.py` responsibilities (each a small, testable function):
- `find_field_patches(butler, skymap, ra, dec, radius_deg)` → list of (tract, patch)
  overlapping the cone, via `sphgeom.Region.from_ivoa_pos` +
  `query_dimension_records("patch", where="patch.region OVERLAPS :region")`.
- `probe_object_schema(butler, tract, patch, skymap, bands)` → discover the set of
  `{band}_{algo}Flux` columns present; return the list of calculators and the exact
  column names to load. Raises a clear error if no flux columns found.
- `load_objects(butler, patches, columns, primary_only)` → concat per-patch
  `butler.get("object", dataId, parameters={"columns": columns})`; applies
  `detect_isPrimary` cut when `primary_only`.
- `fluxes_to_mags(df, calculators, bands)` → add `{band}_{algo}_mag`,
  `{band}_{algo}_magErr`; `mag = -2.5*log10(flux_nJy) + 31.4`,
  `magErr = (2.5/ln10) * fluxErr/flux`; flux ≤ 0 or non-finite → NaN.
- `save_catalog(df, out_dir, field)` → parquet + csv.
- `make_diagnostics(df, out_dir, field)` → mag histograms per band/algo, g−r
  colour–magnitude, magErr-vs-mag, sky scatter. `matplotlib Agg`.

## Notebook cell order

1. Imports.
2. USER CONFIG (repo, 4 stage collections, skymap `lsst_cells_v2`, `FIELD`, radius,
   bands, `PRIMARY_ONLY=True`, output dir). DDF-coords dict embedded.
3. Butler init + load skymap.
4. `find_field_patches` → tracts/patches for the field.
5. `probe_object_schema` → calculators + column list (printed for the user).
6. `load_objects` → concatenated dataframe (column-subset for RAM; `detect_isPrimary`).
7. `fluxes_to_mags`.
8. Assemble final wide catalog: `objectId, coord_ra, coord_dec, tract, patch` +
   per (band × algo) `mag`, `magErr` (+ raw flux, fluxErr, flag).
9. `save_catalog` → `objectcat_<FIELD>.{parquet,csv}`.
10. `make_diagnostics`.

## Fixed decisions

- Magnitude system: AB, nJy zeropoint 31.4. Object fluxes already calibrated.
- Calculators discovered dynamically (survives DP2 schema drift) — nothing hardcoded.
- `detect_isPrimary=True` default (dedup across tract/patch boundaries), exposed as
  `PRIMARY_ONLY` flag.
- One field per run, cone-selected.
- Runs on USDF RSP notebook (Butler auto-configured); not runnable on the local
  machine (no lsst stack).

## Success criterion

Launching the notebook on USDF with `FIELD` set yields a saved
`objectcat_<FIELD>.parquet` whose columns include, for each band and each available
calculator, a magnitude and its error — plus object id and sky position.
