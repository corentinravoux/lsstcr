# LSST coadd Object catalogue — recommended quality cuts

Research 2026-07-20 for the `lsstcr` coadd-object notebook. Sources: Rubin DP1
[flag recommendations](https://dp1.lsst.io/products/flags/flag_recommendations.html)
and [flag definitions](https://dp1.lsst.io/products/flags/flag_definitions.html);
DP0.2 [data-products guidance](https://dp0-2.lsst.io/); DP1 Object schema on
[sdm-schemas](https://sdm-schemas.lsst.io/dp1.html). Flag convention: **True /
nonzero = bad → reject**; a good object has the flag `= 0`.

## 1. Deduplication / validity (always)

- **`detect_isPrimary = True`** — the single most important cut. True means: no
  deblend children present (parent removed when children exist, and vice-versa),
  inside the inner region of both patch and tract, and not a pseudo-filter
  detection. Removes duplicates, deblend parents/children, and sky objects.
  Skipping it (or the column being absent) inflates counts massively.
- **`sky_object = False`** — empty-sky measurement rows (redundant once
  `detect_isPrimary` is applied, but cheap insurance).

## 2. Base pixel/measurement flags (all science cases), on the band of interest

Reject where any is True:

| Column (`<band>_…`) | Meaning |
|---|---|
| `psfFlux_flag` | PSF flux measurement failed |
| `pixelFlags_saturatedCenter` | saturated pixel in central 3×3 (critical) |
| `pixelFlags_crCenter` | cosmic ray at centre |
| `pixelFlags_interpolatedCenter` | interpolated pixel at centre (affects core) |
| `pixelFlags_bad` | known bad detector pixels in footprint |
| `pixelFlags_sensor_edgeCenter` | object centre on a detector edge |
| `invalidPsfFlag` | PSF model invalid at the object |

Stricter footprint-level options (optional): `pixelFlags_saturated`,
`pixelFlags_cr`, `pixelFlags_interpolated`.

## 3. Per-estimator failure flag

Add the flag for whichever flux you use:
`psfFlux_flag`, `cModel_flag`, `kronFlux_flag`, `gaapFlux_flag` (one flag for all
GaaP variants), `sersic_flag`. Note the spelling `cModel_flag` (not
`cModelFlux_flag`).

## 4. Star / galaxy separation

- `<band>_extendedness` = **0** → point source (star); **1** → extended (galaxy).
- `<band>_extendedness_flag = True` → classifier failed, value unreliable.
- `refExtendedness` — the reference-band version.

## 5. Signal-to-noise / depth

- A magnitude-error cut is the effective lever against the faint spurious tail:
  `magErr <= 0.2` ≈ S/N ≥ 5 (`S/N ≈ 1.0857 / magErr`).
- DP0.2 guidance uses a flux floor ~360 nJy (~25th mag) for a similar purpose.

## 6. Multi-band note

When a science case needs detections in several bands, require the flux and key
pixel flags valid in **each** band used (the notebook applies the flag cut on the
single `SELECT_BAND`; extend `reject_flags` per band if needed).

## Mapping to the notebook / `libObjectCatalog.py`

- §1 → `PRIMARY_ONLY`, `EXCLUDE_SKY`.
- §2–§3 → `DEFAULT_QUALITY_FLAGS` + `REJECT_SELECT_ALGO_FLAG`
  (`resolve_quality_columns`), rejected on `SELECT_BAND`.
- §4 → `EXTENDEDNESS` (`"star"`/`"galaxy"`).
- §5 → `MAX_MAGERR` (and `MAG_MIN`/`MAG_MAX`).
- Every stage is reported in the run's attrition line.
