# Code review of the lsstcr object-magnitude notebooks vs LSST documentation

Date 2026-07-20. Scope: `notebooks/01_ReadCoaddObjects/` (Butler, dp2_prep/USDF) and
`notebooks/02_eDP2/` (TAP + Butler, eDP2). Sources checked: DP2 schema
(sdm-schemas.lsst.io/dp2.html), DP1/DP2 flag recommendations & definitions
(dp1.lsst.io/products/flags), DP2 observations & data-access pages, DP0.2 guidance.

## 1. Verified against the docs

| Topic | Doc fact | Code |
|---|---|---|
| `object` dimensions | `{skymap, tract}` — one table **per tract** | now reads once per tract (was per-patch → duplicated) |
| Coordinates | `coord_ra`/`coord_dec` = ICRS **degrees** | radius cut uses haversine in degrees ✓ |
| Fluxes | nanojansky (`<band>_<algo>Flux`) | ✓ |
| AB magnitude | `m = -2.5·log10(f_nJy) + 31.4` = `scisql_nanojanskyToAbMag` | ✓ (used only where no catalogue Mag) |
| **Magnitude columns** | catalogue **provides** `<band>_psfMag/MagErr`, `<band>_cModelMag/MagErr` (psf & cModel only) | **now used directly** for cut & output; kron/gaap computed from flux |
| Visit/input count | `<band>_inputCount` "images contributing at center" | **added** to output (per band) |
| Dedup | `detect_isPrimary=True` removes children/parents, patch/tract overlaps, sky | ✓ (per-tract read + this flag) |
| Quality flags | psfFlux_flag, pixelFlags_{saturated,cr,interpolated}Center, bad, sensor_edgeCenter, invalidPsfFlag (True=bad) + estimator flag | ✓ `DEFAULT_QUALITY_FLAGS` |
| Star/galaxy | `<band>_extendedness` 0=star, 1=galaxy | ✓ |
| Sérsic | **no** `<band>_sersicFlux`/Mag in DP2 Object | auto-dropped by schema probe (harmless) |

## 2. What changed in this review

- **Magnitudes are taken from the catalogue** (`<band>_psfMag`, `<band>_cModelMag`
  and their `MagErr`) instead of recomputing from flux. The magnitude and
  magnitude-error **cuts** therefore act on the catalogue's own `SELECT_BAND`
  `SELECT_ALGO` magnitude (default `i_cModelMag` / `i_cModelMagErr`). Kron/GaaP,
  which have no catalogue Mag column, are still converted from flux with the same
  `31.4` zeropoint. In the TAP path the cut is now `WHERE i_cModelMag BETWEEN …`
  and `i_cModelMagErr <= …` (not the previous flux-space translation).
- **`<band>_inputCount`** (number of input visits/images per band) added to the
  loaded columns and to the output catalogue.

## 3. Earlier bugs found & fixed this session (context for "mixed feelings")

1. **`object` is per-tract, not per-patch.** The original loop read the whole
   tract table once per patch → every object duplicated ~(patches/tract)×. This
   inflated counts and defeated the magnitude cut (the catalogue was full of
   duplicates at all magnitudes). Fixed: iterate distinct tracts, read once.
2. **Magnitude cut silently skipped** when the selection estimator was
   unavailable → the whole unfiltered catalogue was written. Fixed: raises now.
3. **Per-tract heterogeneous coverage**: the schema probe read only `patches[0]`,
   so a band present in only some tracts was dropped field-wide. Fixed:
   `union_patches` probe + per-tract column intersection + full-union output schema.
4. **260 GB output**: every `*Flux` matched as an "estimator" (all aperture radii,
   GaaP variants) and no cuts. Fixed: curated estimators + magnitude/S-N/flag/
   extendedness/radius cuts + mag-only output.

## 4. Known caveats & recommendations (not bugs, but read before trusting numbers)

- **Selection band/estimator matters.** The mag/S-N cut is on **one** reference
  band+estimator (default `i`/`cModel`). Other-band magnitudes are unrestricted
  (needed for colours). For a **star** sample prefer `SELECT_ALGO="psf"` (and
  `EXTENDEDNESS="star"`); cModel is a galaxy-oriented total flux.
- **Forced, reference-band-driven photometry.** `<band>_<algo>Flux` is measured at
  the reference-detection position consistently across bands; this is the standard
  basis for colours but is not an independent per-band detection.
- **Star/galaxy classifier.** `refExtendedness` is the recommended single
  classifier; the code uses `<band>_extendedness` on the selection band. Switch to
  `refExtendedness` if you want the reference-band decision.
- **Coverage is very non-uniform in eDP2** (early commissioning). Some fields/bands
  have no coadd/object at all (e.g. **XMM-LSS has no object catalogue** — every
  tract raises). Use `02_XMMLSS_FullScan.ipynb` to see per-band coverage before
  trusting a field.
- **One tract's `object` table is read whole** (column-subset) into memory. Fine
  for the fields with data; if a very dense tract strains 16 GB, we can add
  row-batched reads within a tract.
- **`sersic`** in the notebook-01 default `CALCULATORS` is auto-dropped (absent in
  DP2). Harmless; can be removed from the default.

## 5. Verification status

Logic verified with mock Butler/TAP: per-tract dedup (no duplication), missing
tract skip, union probe catches a band present in only some tracts, catalogue
Mag/MagErr used verbatim (not recomputed) for psf/cModel with kron computed,
`inputCount` carried, magnitude & S-N cuts respected. End-to-end runs on real
USDF/RSP data still require the user (no stack locally).
