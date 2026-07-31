# 02_eDP2 — object magnitude catalogue on Early Data Preview 2

Adapts notebook 01 to **Early Data Preview 2 (eDP2)**, released 2026-07-27 on the
Rubin Science Platform (`data.lsst.cloud`). eDP2 is DP2 phase 1: **deep-coadd
images + all catalogs**, Science Pipelines v30, LSSTCam Apr 2025 – Jan 2026.

Two access paths (build/use whichever fits):

| | `tap/` (recommended) | `butler/` |
|---|---|---|
| Service | RSP **TAP / ADQL** (`dp2.Object`) | Gen3 **Butler** (`object` per patch) |
| Cuts | server-side in ADQL | client-side, streamed per patch |
| Dedup | table already primary-only | `detect_isPrimary` applied here |
| Memory | tiny (only selected rows) | one patch at a time |
| Runs | RSP **or local** (pyvo + token) | RSP only |
| Use when | you want the catalogue | you also need images (`deep_coadd`) |

Both produce the same product: one row per selected object with
`{band}_{estimator}_mag` / `_magErr` for every band and estimator, plus id and
position. Magnitudes are AB from nanojansky (`m = -2.5·log10(f) + 31.4`), identical
convention, so the two are directly comparable.

## `tap/` — TAP / ADQL (recommended)

`02_ExtractObjectMagnitudes_TAP.ipynb` + `libObjectCatalogTAP.py`. Builds an ADQL
cone query on `dp2.Object` with the magnitude / S-N / quality-flag / star-galaxy
cuts in the `WHERE` clause (mag & S/N cuts expressed in flux space, so no server
SQL function is required), converts to magnitudes client-side, saves parquet. The
`dp2.Object` table is already deduplicated, so no `detect_isPrimary`.

## `butler/` — Butler variant

`02_ExtractObjectMagnitudes_Butler.ipynb` reuses the **same engine** as notebook 01
(`libObjectCatalog.py`, imported via a relative path); all cuts and the
streaming/memory handling carry over unchanged.

**Repo/collection names are site-dependent.** `dp2` is the alias on the **RSP**
(`data.lsst.cloud`); **USDF uses different aliases** (in
`/sdf/group/rubin/shared/data-repos.yaml`), so `Butler('dp2')` fails there. The
notebook therefore **auto-discovers**: section 0 lists the repos known to your site
(`Butler.get_known_repos()`), and section 2 tries `REPO_CANDIDATES`
(`dp2`, `dp2_prep`, `embargo`, `main`), keeps the first that actually has DP2
collections (matching `COLLECTION_GLOB="*DP2*"`), and auto-picks the DRP
collection(s). Set `REPO` / `COLLECTIONS` explicitly to override. On USDF the repo
is typically `dp2_prep` with a `LSSTCam/runs/DRP/DP2/...` collection.

## The magnitude cut (important)

The magnitude / S-N cut acts on the **selection band + estimator only**
(`SELECT_BAND` / `SELECT_ALGO`, e.g. `i` / `cModel`). Other-band magnitudes in the
output are intentionally left unrestricted so you keep colours — so seeing e.g.
`r_psf_mag` values outside `[MAG_MIN, MAG_MAX]` is expected, not a broken cut.

Both notebooks now guard against the real failure mode: if the cut cannot be
applied (selection estimator/band absent), the Butler engine **raises** and the
TAP query **errors** — neither will silently pass the full unfiltered catalogue
(which was the cause of the earlier bloated counts). Each notebook has a
**verification cell** that prints the selection-band magnitude range and asserts
it is within the requested cut.

## eDP2 schema notes

Object columns match DP1: per-band `<band>_psfFlux`, `_cModelFlux`, `_kronFlux`,
`_gaap1p0Flux` (nJy); flags `<band>_cModel_flag`, `_psfFlux_flag`, `_gaapFlux_flag`,
`_kronFlux_flag`, `_pixelFlags_*Center`, `_invalidPsfFlag`; `<band>_extendedness`.
The consolidated `dp2.Object` (TAP) has **no** Sersic flux and no `detect_isPrimary`
column (it is pre-filtered to primary); the per-patch Butler `object` does carry
`detect_isPrimary`.
