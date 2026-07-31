#!/usr/bin/env python
"""
libObjectCatalog.py
===================
Reusable engine behind ``01_ExtractObjectMagnitudes.ipynb``.

Reads the LSST coadd ``object`` catalogue (the measurement catalogue produced by
running detection + measurement on the ``deep_coadd`` images) for one field on a
Gen3 Butler repository, and turns the per-band calibrated fluxes into AB
magnitudes and errors for *every* magnitude calculator present in the schema
(PSF, cModel, Kron, GaaP, Sersic, aperture, calib, ...).

Design notes
------------
- Nothing about the flux calculators is hard-coded: the available algorithms are
  discovered from the schema at runtime, so the code survives DP2 schema drift.
- Object fluxes in the ``object`` table are already photometrically calibrated and
  stored in nanojansky (nJy); the AB magnitude is therefore a direct conversion
  and no ``PhotoCalib`` lookup is needed.
- Only the columns actually needed are pulled from the Butler
  (``parameters={"columns": ...}``) to keep the memory footprint small on the RSP.

Author: Corentin Ravoux (with Claude Code)
Created: 2026-07-16
"""

from __future__ import annotations

import gc
import logging
import os
import re

import numpy as np
import pandas as pd

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s  %(levelname)-8s  %(message)s",
    datefmt="%H:%M:%S",
)
log = logging.getLogger("libObjectCatalog")

# AB magnitude zero-point for fluxes expressed in nanojansky:
#   m_AB = -2.5 * log10(f_nJy) + 31.4
AB_ZP_NJY = 31.4

# Columns that identify / position an object and must always be carried through.
ID_COLUMNS = ["objectId", "coord_ra", "coord_dec", "tract", "patch"]

# Column used to select deblended, non-duplicated primary detections.
PRIMARY_FLAG = "detect_isPrimary"

# The major coadd magnitude estimators, in priority order. This is the default
# curated set: PSF (point sources), cModel (standard galaxy total flux), Kron,
# GaaP 1.0" (the recommended flux for colours), and Sersic. It deliberately
# excludes the many aperture radii (ap03..ap70) and GaaP variants, which multiply
# the column count without adding much for a general-purpose catalogue.
DEFAULT_CALCULATORS = ["psf", "cModel", "kron", "gaap1p0", "sersic"]

# DP1-recommended base quality flags for a clean object sample (from
# https://dp1.lsst.io/products/flags/flag_recommendations.html). Each is True when
# the object is bad, so the cut *rejects* rows where any is True. These are bare
# suffixes; at runtime they are prefixed with the selection band (e.g. "i_").
DEFAULT_QUALITY_FLAGS = [
    "psfFlux_flag",                     # PSF flux measurement failed
    "pixelFlags_saturatedCenter",       # saturated pixel in the 3x3 centre
    "pixelFlags_crCenter",              # cosmic ray at the centre
    "pixelFlags_interpolatedCenter",    # interpolated pixel at the centre
    "pixelFlags_bad",                   # known bad detector pixels in footprint
    "pixelFlags_sensor_edgeCenter",     # object centre on a detector edge
    "invalidPsfFlag",                   # PSF model invalid at the object
]


def algo_flag_name(algo: str) -> str:
    """Return the measurement-failure flag column suffix for an estimator.

    e.g. ``psf`` -> ``psfFlux_flag``, ``cModel`` -> ``cModel_flag``,
    ``kron`` -> ``kronFlux_flag``, any ``gaap*`` -> ``gaapFlux_flag``,
    ``sersic`` -> ``sersic_flag``.
    """
    if algo == "psf":
        return "psfFlux_flag"
    if algo == "cModel":
        return "cModel_flag"
    if algo == "kron":
        return "kronFlux_flag"
    if algo.startswith("gaap"):
        return "gaapFlux_flag"
    if algo == "sersic":
        return "sersic_flag"
    return f"{algo}Flux_flag"


def resolve_quality_columns(
    select_band: str,
    select_algo: "str | None" = None,
    quality_flags: "list[str] | None" = None,
    reject_select_algo_flag: bool = True,
) -> list[str]:
    """Build the list of band-prefixed quality-flag columns to reject on.

    Uses :data:`DEFAULT_QUALITY_FLAGS` unless *quality_flags* is given, and adds
    the selection estimator's own failure flag when *reject_select_algo_flag*.
    Only names are produced here; missing columns are ignored downstream.
    """
    flags = DEFAULT_QUALITY_FLAGS if quality_flags is None else quality_flags
    cols = [f"{select_band}_{f}" for f in flags]
    if reject_select_algo_flag and select_algo:
        cols.append(f"{select_band}_{algo_flag_name(select_algo)}")
    seen: set[str] = set()
    out: list[str] = []
    for c in cols:
        if c not in seen:
            seen.add(c)
            out.append(c)
    return out


# ---------------------------------------------------------------------------
# Geometry: which tracts / patches cover the requested field
# ---------------------------------------------------------------------------
def find_field_patches(butler, ra_deg: float, dec_deg: float, radius_deg: float) -> list[dict]:
    """Return the ``{tract, patch}`` data-ids whose region overlaps a cone.

    Parameters
    ----------
    butler : lsst.daf.butler.Butler
        An initialised Butler (collections already set).
    ra_deg, dec_deg : float
        Cone centre, ICRS degrees.
    radius_deg : float
        Cone radius in degrees.

    Returns
    -------
    list of dict
        One ``{"tract": int, "patch": int}`` per overlapping patch, sorted.
    """
    import lsst.sphgeom as sphgeom

    region = sphgeom.Region.from_ivoa_pos(f"CIRCLE {ra_deg} {dec_deg} {radius_deg}")
    patch_recs = butler.query_dimension_records(
        "patch",
        where="patch.region OVERLAPS :region",
        bind={"region": region},
    )
    # Read tract/patch from each record's dataId mapping rather than from
    # attributes: the patch DimensionRecord does not expose a plain ``.patch``
    # attribute, but its dataId always carries {skymap, tract, patch}.
    patches = sorted(
        ({"tract": r.dataId["tract"], "patch": r.dataId["patch"]} for r in patch_recs),
        key=lambda d: (d["tract"], d["patch"]),
    )
    tracts = sorted({d["tract"] for d in patches})
    log.info(
        "Field cone (%.4f, %+.4f, r=%.2f deg): %d patches across %d tract(s) %s",
        ra_deg,
        dec_deg,
        radius_deg,
        len(patches),
        len(tracts),
        tracts,
    )
    return patches


# ---------------------------------------------------------------------------
# Schema probe: discover the available magnitude calculators
# ---------------------------------------------------------------------------
# A flux column looks like "<band>_<algo>Flux"; its error is "<band>_<algo>FluxErr"
# and (optionally) a quality flag "<band>_<algo>Flux_flag".
_FLUX_RE = re.compile(r"^(?P<band>[a-zA-Z]+)_(?P<algo>.+)Flux$")


def discover_calculators(columns: list[str], bands: list[str], wanted: list[str] | None = None) -> list[str]:
    """Return the list of flux algorithms present for the requested bands.

    An algorithm is kept only if, for at least one requested band, both the flux
    and its error column exist.

    If *wanted* is given, the result is restricted to that curated set and
    returned in *wanted* order (missing ones are silently dropped). Otherwise
    every algorithm found in the schema is returned, sorted — note this can be
    dozens of columns (all aperture radii, all GaaP variants, ...).
    """
    colset = set(columns)
    present: set[str] = set()
    for col in columns:
        m = _FLUX_RE.match(col)
        if not m or m.group("band") not in bands:
            continue
        algo = m.group("algo")
        if f"{m.group('band')}_{algo}FluxErr" in colset:
            present.add(algo)
    if wanted is not None:
        return [a for a in wanted if a in present]
    return sorted(present)


def object_dataid(skymap: str, ref: dict) -> dict:
    """Build the ``object`` dataId. The ``object`` table is dimensioned by
    ``{skymap, tract}`` (one table per tract, not per patch), so only the tract of
    *ref* is used; any ``patch`` key is ignored."""
    return {"skymap": skymap, "tract": ref["tract"]}


def get_object_columns(butler, ref: dict, skymap: str) -> list[str]:
    """Return the column names of a tract's ``object`` table without reading rows.

    Tries the schema-only ``object.columns`` derived component first; falls back to
    reading the tract table and taking its columns. Raises (propagates
    ``DatasetNotFoundError``) if the tract has no ``object`` table at all.
    """
    dataid = object_dataid(skymap, ref)
    try:
        cols = butler.get("object.columns", dataId=dataid)
        return [str(c) for c in list(cols)]
    except Exception:  # noqa: BLE001 - component often unavailable; read the table instead
        pass
    # Fall back to reading the tract table's columns. If the tract has no object
    # table this raises (DatasetNotFoundError) and the caller skips the tract.
    df = butler.get("object", dataId=dataid)
    if not isinstance(df, pd.DataFrame):
        df = df.to_pandas()
    cols = list(df.columns)
    del df
    gc.collect()
    return cols


def _one_patch_per_tract(patches: list[dict]) -> list[dict]:
    """Return one representative patch per distinct tract, preserving order."""
    seen: set = set()
    out: list[dict] = []
    for p in patches:
        if p["tract"] not in seen:
            seen.add(p["tract"])
            out.append(p)
    return out


def probe_object_schema(
    butler,
    patch_dataid: dict,
    skymap: str,
    bands: list[str],
    wanted: list[str] | None = None,
    extra_columns: "list[str] | None" = None,
    union_patches: "list[dict] | None" = None,
) -> tuple[list[str], list[str]]:
    """Inspect the ``object`` schema (columns only, no row data loaded).

    By default the schema is read from the single ``patch_dataid``. eDP2 object
    tables can differ **per tract** (a band coadd may exist in one tract of a field
    but not another). Pass ``union_patches`` (e.g. all the field's patches) to
    probe the **union** of columns across one patch per distinct tract, so a band
    present in *any* tract is kept — otherwise a band missing from the first patch
    would be dropped for the whole field.

    Parameters
    ----------
    wanted : list of str, optional
        Curated set of estimators to keep (e.g. :data:`DEFAULT_CALCULATORS`). When
        given, only these are loaded/converted — this is what keeps the catalogue
        small. When ``None`` every estimator in the schema is used (dozens).

    Returns
    -------
    calculators : list of str
        Flux algorithms that will be used, for the requested bands.
    load_columns : list of str
        The exact subset of columns to pull from the Butler: the id/position
        columns, the primary flag, and every ``<band>_<algo>Flux``,
        ``<band>_<algo>FluxErr`` and ``<band>_<algo>Flux_flag`` present.

    Raises
    ------
    RuntimeError
        If none of the requested estimators expose per-band flux columns (in
        which case magnitudes cannot be derived from this dataset).
    """
    if union_patches:
        reps = _one_patch_per_tract(union_patches)
        colsets = []
        for p in reps:
            try:
                colsets.append(set(get_object_columns(butler, p, skymap)))
            except Exception as exc:  # noqa: BLE001 - tract may have no object table
                log.warning("tract %s: no object table (%s)", p["tract"], type(exc).__name__)
        if not colsets:
            raise RuntimeError(
                "No 'object' table found for any tract of the field "
                f"(tracts tried: {[p['tract'] for p in reps]}). The field may have no "
                "object catalogue in this release, or the collections are wrong."
            )
        all_cols = sorted(set().union(*colsets))
        log.info("Union schema probe: %d/%d tract(s) have object, %d distinct columns", len(colsets), len(reps), len(all_cols))
    else:
        all_cols = get_object_columns(butler, patch_dataid, skymap)

    calculators = discover_calculators(all_cols, bands, wanted=wanted)
    if not calculators:
        available = discover_calculators(all_cols, bands)
        raise RuntimeError(
            "None of the requested estimators have '<band>_<algo>Flux' columns in "
            f"the 'object' table for dataId={dataid}. "
            f"wanted={wanted}; estimators actually present: {available[:40]}"
        )

    colset = set(all_cols)
    load_columns: list[str] = [c for c in ID_COLUMNS if c in colset]
    if PRIMARY_FLAG in colset:
        load_columns.append(PRIMARY_FLAG)
    else:
        log.warning(
            "'%s' is NOT in the object schema — the primary/dedup cut cannot be "
            "applied and the catalogue will contain deblend parents+children and "
            "patch-overlap duplicates. Columns like it: %s",
            PRIMARY_FLAG,
            [c for c in all_cols if "primary" in c.lower() or "isDeblended" in c or "Inner" in c][:8],
        )
    # Carry quality columns used to clean the sample, when present.
    for extra in ["sky_object", *(extra_columns or [])]:
        if extra in colset and extra not in load_columns:
            load_columns.append(extra)
    for band in bands:
        for algo in calculators:
            # Flux/err/flag plus the catalogue's own AB magnitude columns
            # (present for psf and cModel only; Mag/MagErr are used directly
            # instead of recomputing from flux when available).
            for suffix in ("Flux", "FluxErr", "Flux_flag", "Mag", "MagErr"):
                col = f"{band}_{algo}{suffix}"
                if col in colset:
                    load_columns.append(col)
        # per-band number of input visits/images contributing to the coadd
        if f"{band}_inputCount" in colset:
            load_columns.append(f"{band}_inputCount")

    # De-duplicate (a quality flag such as "<band>_psfFlux_flag" can also be an
    # estimator's Flux_flag); duplicate names would produce a 2-D column on read.
    load_columns = list(dict.fromkeys(load_columns))

    log.info("Schema probe: %d calculators found: %s", len(calculators), calculators)
    log.info(
        "Schema probe: %d columns will be loaded (of %d total in the table)",
        len(load_columns),
        len(all_cols),
    )
    return calculators, load_columns


# ---------------------------------------------------------------------------
# Load the object catalogue for the field
# ---------------------------------------------------------------------------
def load_objects(
    butler,
    patches: list[dict],
    skymap: str,
    load_columns: list[str],
    primary_only: bool = True,
) -> pd.DataFrame:
    """Concatenate the ``object`` tables for every patch of the field.

    Only ``load_columns`` are pulled from the Butler to limit memory use. When
    ``primary_only`` and the ``detect_isPrimary`` column is present, non-primary
    rows (duplicate detections across tract/patch boundaries and pre-deblend
    parents) are dropped.
    """
    frames: list[pd.DataFrame] = []
    n_total = 0
    tract_refs = _one_patch_per_tract(patches)  # object is per-tract; read each once
    for i, ref in enumerate(tract_refs):
        dataid = object_dataid(skymap, ref)
        try:
            df = butler.get("object", dataId=dataid, parameters={"columns": load_columns})
        except Exception as exc:  # noqa: BLE001 - tract may have no object table
            log.warning("  tract %s: no object table (%s); skipping", ref["tract"], type(exc).__name__)
            continue
        if not isinstance(df, pd.DataFrame):
            df = df.to_pandas()
        n_total += len(df)
        if primary_only and PRIMARY_FLAG in df.columns:
            df = df[df[PRIMARY_FLAG]].copy()
        frames.append(df)
        log.info("  loaded tract %d/%d (tract=%s, %d rows)", i + 1, len(tract_refs), ref["tract"], len(df))

    if not frames:
        raise RuntimeError("No object tables could be loaded for any tract of the field.")

    cat = pd.concat(frames, ignore_index=True)
    log.info(
        "Loaded %d objects (%d before primary cut) across %d tract(s)",
        len(cat),
        n_total,
        len(frames),
    )
    return cat


# ---------------------------------------------------------------------------
# Flux -> AB magnitude
# ---------------------------------------------------------------------------
def flux_to_mag(flux_njy: np.ndarray, flux_err_njy: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Convert nanojansky flux + error to AB magnitude + error.

    Non-positive or non-finite fluxes yield NaN magnitudes (and NaN errors).
    ``magErr = (2.5 / ln 10) * fluxErr / flux``.
    """
    flux = np.asarray(flux_njy, dtype=float)
    ferr = np.asarray(flux_err_njy, dtype=float)

    good = np.isfinite(flux) & (flux > 0)
    mag = np.full(flux.shape, np.nan)
    mag[good] = -2.5 * np.log10(flux[good]) + AB_ZP_NJY

    magerr = np.full(flux.shape, np.nan)
    good_err = good & np.isfinite(ferr)
    magerr[good_err] = (2.5 / np.log(10.0)) * ferr[good_err] / flux[good_err]
    return mag, magerr


def fluxes_to_mags(df: pd.DataFrame, calculators: list[str], bands: list[str]) -> pd.DataFrame:
    """Add ``{band}_{algo}_mag`` / ``{band}_{algo}_magErr`` columns in place.

    Preference order for each (band, algo):

    1. Use the catalogue's own AB magnitude columns ``{band}_{algo}Mag`` /
       ``{band}_{algo}MagErr`` when present (LSST provides these for psf and
       cModel). These are the authoritative values — no recomputation.
    2. Otherwise compute from the nanojansky flux (kron, gaap, ... have no Mag
       column): ``m = -2.5*log10(f_nJy) + 31.4``.

    Returns the same dataframe for convenience.
    """
    n_cat = 0
    n_calc = 0
    for band in bands:
        for algo in calculators:
            out_m = f"{band}_{algo}_mag"
            out_e = f"{band}_{algo}_magErr"
            cat_m = f"{band}_{algo}Mag"
            cat_e = f"{band}_{algo}MagErr"
            fcol = f"{band}_{algo}Flux"
            ecol = f"{band}_{algo}FluxErr"
            if cat_m in df.columns:
                # authoritative catalogue magnitude (+ error)
                df[out_m] = df[cat_m].to_numpy(dtype=float)
                if cat_e in df.columns:
                    df[out_e] = df[cat_e].to_numpy(dtype=float)
                elif fcol in df.columns and ecol in df.columns:
                    _, magerr = flux_to_mag(df[fcol].to_numpy(), df[ecol].to_numpy())
                    df[out_e] = magerr
                else:
                    df[out_e] = np.nan
                n_cat += 1
            elif fcol in df.columns and ecol in df.columns:
                mag, magerr = flux_to_mag(df[fcol].to_numpy(), df[ecol].to_numpy())
                df[out_m] = mag
                df[out_e] = magerr
                n_calc += 1
    log.info("Magnitudes: %d from catalogue Mag columns, %d computed from flux", n_cat, n_calc)
    return df


# ---------------------------------------------------------------------------
# Assemble the final wide catalogue
# ---------------------------------------------------------------------------
def build_catalog(
    df: pd.DataFrame,
    calculators: list[str],
    bands: list[str],
    keep_fluxes: bool = False,
) -> pd.DataFrame:
    """Order and select the output columns.

    Always keeps id/position and, per (band, algo), the magnitude and its error.
    When ``keep_fluxes`` is True the raw ``Flux`` / ``FluxErr`` / ``Flux_flag``
    columns are also kept; by default they are dropped, which roughly halves the
    on-disk size. Any other carried columns (e.g. the primary flag) are dropped.
    """
    suffixes = ("_mag", "_magErr")
    if keep_fluxes:
        suffixes = suffixes + ("Flux", "FluxErr", "Flux_flag")
    ordered: list[str] = [c for c in ID_COLUMNS if c in df.columns]
    for band in bands:
        for algo in calculators:
            for suffix in suffixes:
                col = f"{band}_{algo}{suffix}"
                if col in df.columns:
                    ordered.append(col)
        ic = f"{band}_inputCount"  # per-band number of input visits/images
        if ic in df.columns:
            ordered.append(ic)
    return df[ordered]


def expected_output_columns(calculators: list[str], bands: list[str], keep_fluxes: bool = False) -> list[str]:
    """The full, tract-independent output column list (ids + every band x algo).

    Used as the master schema when streaming, so every patch is reindexed to the
    same columns even when some tracts lack a band (missing values become NaN) —
    this is what lets a band present in only some tracts still appear in the
    catalogue rather than being silently dropped. Includes per-band
    ``{band}_inputCount`` (visit/input count).
    """
    suffixes = ("_mag", "_magErr")
    if keep_fluxes:
        suffixes = suffixes + ("Flux", "FluxErr", "Flux_flag")
    cols = list(ID_COLUMNS)
    for band in bands:
        for algo in calculators:
            for suffix in suffixes:
                cols.append(f"{band}_{algo}{suffix}")
        cols.append(f"{band}_inputCount")
    return cols


# ---------------------------------------------------------------------------
# Spatial selection
# ---------------------------------------------------------------------------
def angular_sep_deg(ra: np.ndarray, dec: np.ndarray, ra0: float, dec0: float) -> np.ndarray:
    """Great-circle separation (degrees) between (ra, dec) arrays and a centre.

    RA/Dec in degrees. Uses the haversine formula (robust at small separations).
    """
    ra_r = np.radians(np.asarray(ra, dtype=float))
    dec_r = np.radians(np.asarray(dec, dtype=float))
    ra0_r = np.radians(ra0)
    dec0_r = np.radians(dec0)
    dphi = dec_r - dec0_r
    dlam = ra_r - ra0_r
    a = np.sin(dphi / 2.0) ** 2 + np.cos(dec0_r) * np.cos(dec_r) * np.sin(dlam / 2.0) ** 2
    return np.degrees(2.0 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0))))


# ---------------------------------------------------------------------------
# Memory helpers
# ---------------------------------------------------------------------------
def downcast_floats(df: pd.DataFrame) -> pd.DataFrame:
    """Downcast float64 columns to float32 in place, except sky coordinates.

    Halves the memory / disk footprint of the flux and magnitude columns. RA/Dec
    are kept float64 to preserve astrometric precision.
    """
    keep64 = {"coord_ra", "coord_dec"}
    for col in df.columns:
        if col in keep64:
            continue
        if df[col].dtype == np.float64:
            df[col] = df[col].astype(np.float32)
    return df


# ---------------------------------------------------------------------------
# Streaming build: one patch at a time, appended to a Parquet file
# ---------------------------------------------------------------------------
def stream_field_catalog(
    butler,
    patches: list[dict],
    skymap: str,
    load_columns: list[str],
    calculators: list[str],
    bands: list[str],
    out_dir: str,
    field: str,
    center: "tuple[float, float] | None" = None,
    radius_deg: "float | None" = None,
    select_band: "str | None" = None,
    select_algo: str = "cModel",
    mag_min: "float | None" = None,
    mag_max: "float | None" = None,
    max_magerr: "float | None" = None,
    reject_flags: "list[str] | None" = None,
    extendedness_col: "str | None" = None,
    extendedness_value: "float | None" = None,
    primary_only: bool = True,
    exclude_sky: bool = True,
    keep_fluxes: bool = False,
    downcast: bool = True,
    write_csv: bool = False,
    tmp_stage: bool = True,
) -> dict:
    """Build the field catalogue patch-by-patch, streaming rows straight to disk.

    This is the memory-safe path: at most one patch's ``object`` table is held in
    RAM at any time. Each patch is loaded (needed columns only), then reduced by a
    sequence of cuts before being appended to the Parquet file:

    1. ``primary_only`` -> keep ``detect_isPrimary`` detections;
    2. fluxes converted to magnitudes;
    3. **radius cut** -> keep objects within ``radius_deg`` of ``center`` (ICRS
       degrees), if both are given -- this restricts the overlapping patches to the
       actual field;
    4. **magnitude cut** -> keep objects whose ``{select_band}_{select_algo}_mag``
       is finite and within ``[mag_min, mag_max]`` -- drops the huge tail of faint
       noise detections;
    5. ``build_catalog`` -> keep only mag + magErr per (band, algo) unless
       ``keep_fluxes``.

    The full catalogue is never materialised in memory.

    Returns
    -------
    dict
        ``{"parquet": path, "csv": path|None, "n_objects": int, "n_seen": int,
        "n_tracts": int, "n_patches": int (alias), "attrition": dict}``.
    """
    import shutil
    import tempfile

    import pyarrow as pa
    import pyarrow.parquet as pq

    os.makedirs(out_dir, exist_ok=True)
    safe_field = re.sub(r"[^\w\-]", "_", field)
    base = os.path.join(out_dir, f"objectcat_{safe_field}")
    parquet_path = base + ".parquet"
    csv_path = (base + ".csv") if write_csv else None

    # Build into a scratch file first, then move to the final location. Keeps the
    # working file off the (possibly small / networked) output filesystem and
    # leaves no half-written catalogue behind if the run is interrupted.
    if tmp_stage:
        tmp_dir = tempfile.mkdtemp(prefix="objectcat_")
        write_parquet_path = os.path.join(tmp_dir, os.path.basename(parquet_path))
        write_csv_path = os.path.join(tmp_dir, os.path.basename(csv_path)) if write_csv else None
        log.info("Staging catalogue in scratch dir: %s", tmp_dir)
    else:
        tmp_dir = None
        write_parquet_path = parquet_path
        write_csv_path = csv_path

    # Reference band/estimator for the magnitude and S/N cuts.
    do_mag_cut = (mag_min is not None) or (mag_max is not None)
    do_snr_cut = max_magerr is not None
    sel_col = sel_err_col = None
    if do_mag_cut or do_snr_cut:
        sband = select_band if select_band is not None else ("i" if "i" in bands else bands[0])
        if select_algo in calculators and sband in bands:
            sel_col = f"{sband}_{select_algo}_mag"
            sel_err_col = f"{sband}_{select_algo}_magErr"
            if do_mag_cut:
                log.info("Magnitude cut on %s: [%s, %s]", sel_col, mag_min, mag_max)
            if do_snr_cut:
                log.info("S/N cut: %s <= %.3f mag (S/N >~ %.1f)", sel_err_col, max_magerr, 1.0857 / max_magerr)
        else:
            # Fail loudly rather than silently writing the whole unfiltered
            # catalogue: a requested magnitude/S-N cut that cannot be applied is a
            # configuration error, not something to skip.
            raise ValueError(
                f"Magnitude/S-N cut requested but the selection estimator "
                f"'{select_algo}' / band '{sband}' is not available "
                f"(available estimators: {calculators}; bands: {bands}). "
                "Set SELECT_BAND/SELECT_ALGO to an available combination, or "
                "disable the cut (mag_min=mag_max=max_magerr=None)."
            )
    do_radius_cut = (center is not None) and (radius_deg is not None)
    if do_radius_cut:
        log.info("Radius cut: objects within %.3f deg of (%.4f, %+.4f)", radius_deg, center[0], center[1])
    reject_flags = list(reject_flags or [])
    if reject_flags:
        log.info("Quality-flag cut (reject if True): %s", reject_flags)
    do_ext_cut = (extendedness_col is not None) and (extendedness_value is not None)
    if do_ext_cut:
        kind = "point sources" if extendedness_value == 0 else "extended sources"
        log.info("Extendedness cut: %s == %s (%s)", extendedness_col, extendedness_value, kind)

    writer: "pq.ParquetWriter | None" = None
    # Full, tract-independent output schema: every patch is reindexed to this, so a
    # band present in only some tracts still appears (NaN where absent) instead of
    # being dropped by whichever patch happened to be written first.
    master_cols: list[str] = expected_output_columns(calculators, bands, keep_fluxes=keep_fluxes)
    n_written = 0
    n_seen = 0
    n_tracts = 0
    # attrition counters (aggregated across tracts)
    att = {"primary": 0, "sky": 0, "flags": 0, "ext": 0, "radius": 0, "mag": 0, "snr": 0}
    primary_warned = False
    flags_missing_warned = False

    # The 'object' table is dimensioned by {skymap, tract} (one table per tract),
    # so we iterate over distinct tracts and read each once. Iterating per patch
    # would re-read (and duplicate) the whole tract table for every patch.
    tract_refs = _one_patch_per_tract(patches)
    log.info("Reading 'object' for %d tract(s): %s", len(tract_refs), [t["tract"] for t in tract_refs])

    try:
        for i, ref in enumerate(tract_refs):
            dataid = object_dataid(skymap, ref)
            try:
                df = butler.get("object", dataId=dataid, parameters={"columns": load_columns})
            except Exception:  # noqa: BLE001 - tract may lack some columns, or have no object table
                try:
                    have = set(get_object_columns(butler, ref, skymap))
                    cols_here = [c for c in load_columns if c in have]
                    df = butler.get("object", dataId=dataid, parameters={"columns": cols_here})
                except Exception as exc:  # noqa: BLE001 - no object table for this tract; skip
                    log.warning("  tract %s: no object table (%s); skipping", ref["tract"], type(exc).__name__)
                    continue
            if not isinstance(df, pd.DataFrame):
                df = df.to_pandas()

            n_seen += len(df)

            # Primary/dedup cut: drops deblend parents+children duplicates and
            # patch/tract-overlap duplicates. This is usually the biggest reducer.
            if primary_only:
                if PRIMARY_FLAG in df.columns:
                    df = df[df[PRIMARY_FLAG]].copy()
                elif not primary_warned:
                    log.warning(
                        "primary_only=True but '%s' is absent — NOT de-duplicating; "
                        "expect inflated, duplicated counts.",
                        PRIMARY_FLAG,
                    )
                    primary_warned = True
            att["primary"] += len(df)

            # Drop empty-sky measurement objects.
            if exclude_sky and "sky_object" in df.columns:
                df = df[~df["sky_object"].astype(bool)]
            att["sky"] += len(df)

            # Quality-flag cut: reject rows where any recommended flag is True.
            present_flags = [c for c in reject_flags if c in df.columns]
            if reject_flags and not present_flags and not flags_missing_warned:
                log.warning("None of the requested quality flags %s are in the schema; flag cut skipped.", reject_flags)
                flags_missing_warned = True
            if present_flags:
                bad = np.zeros(len(df), dtype=bool)
                for c in present_flags:
                    bad |= df[c].fillna(True).to_numpy(dtype=bool)
                df = df[~bad]
            att["flags"] += len(df)

            # Extendedness (star/galaxy) selection.
            if do_ext_cut and extendedness_col in df.columns:
                ev = df[extendedness_col].to_numpy()
                df = df[np.isfinite(ev) & (ev == extendedness_value)]
            att["ext"] += len(df)

            fluxes_to_mags(df, calculators, bands)

            # Radius cut: restrict overlapping patches to the actual field.
            if do_radius_cut and {"coord_ra", "coord_dec"}.issubset(df.columns):
                sep = angular_sep_deg(df["coord_ra"].to_numpy(), df["coord_dec"].to_numpy(), center[0], center[1])
                df = df[sep <= radius_deg]
            att["radius"] += len(df)

            # Magnitude cut: drop the faint noise tail (and any saturated bright).
            # (The pre-loop check already raised if the selection estimator/band is
            # absent everywhere; here a per-tract gap just means those objects have
            # no selection measurement, so they cannot pass the cut -> drop them.)
            if do_mag_cut:
                if sel_col not in df.columns:
                    df = df.iloc[0:0]
                else:
                    m = df[sel_col].to_numpy()
                    keep = np.isfinite(m)
                    if mag_min is not None:
                        keep &= m >= mag_min
                    if mag_max is not None:
                        keep &= m <= mag_max
                    df = df[keep]
            att["mag"] += len(df)

            # S/N cut: keep only well-measured objects (small magnitude error).
            if do_snr_cut:
                if sel_err_col not in df.columns:
                    df = df.iloc[0:0]
                else:
                    e = df[sel_err_col].to_numpy()
                    df = df[np.isfinite(e) & (e <= max_magerr)]
            att["snr"] += len(df)

            if len(df) == 0:
                continue

            df = build_catalog(df, calculators, bands, keep_fluxes=keep_fluxes)
            # Reindex to the full output schema so every row group is identical
            # (columns for bands absent in this patch's tract become NaN), then
            # downcast so those NaN-filled columns share the float32 dtype too.
            df = df.reindex(columns=master_cols)
            # inputCount is integer but becomes NaN where a tract lacks it; make it
            # uniformly float32 so every row group has the same schema.
            for ic in [c for c in df.columns if c.endswith("_inputCount")]:
                df[ic] = df[ic].astype("float32")
            if downcast:
                df = downcast_floats(df)

            table = pa.Table.from_pandas(df, preserve_index=False)
            if writer is None:
                writer = pq.ParquetWriter(write_parquet_path, table.schema)
            else:
                table = table.cast(writer.schema)
            writer.write_table(table)

            if write_csv:
                df.to_csv(write_csv_path, mode="a", header=(n_tracts == 0), index=False)

            n_written += len(df)
            n_tracts += 1
            log.info(
                "  tract %d/%d  tract=%s  +%d objects  (total %d)",
                i + 1,
                len(tract_refs),
                ref["tract"],
                len(df),
                n_written,
            )

            del df, table
            gc.collect()
    finally:
        if writer is not None:
            writer.close()

    if n_written == 0:
        if tmp_dir is not None:
            shutil.rmtree(tmp_dir, ignore_errors=True)
        raise RuntimeError(
            "No objects were written: none of the field's tracts have an 'object' "
            "table (or all objects were cut). Check field/collections."
        )

    # Move the finished catalogue from scratch to its final location.
    if tmp_dir is not None:
        shutil.move(write_parquet_path, parquet_path)
        if write_csv:
            shutil.move(write_csv_path, csv_path)
        shutil.rmtree(tmp_dir, ignore_errors=True)

    log.info("Streamed catalogue: %d objects across %d tract(s)", n_written, n_tracts)
    log.info(
        "Attrition:  loaded %d -> primary %d -> non-sky %d -> flags %d -> ext %d "
        "-> in-radius %d -> mag %d -> SN %d",
        n_seen,
        att["primary"],
        att["sky"],
        att["flags"],
        att["ext"],
        att["radius"],
        att["mag"],
        att["snr"],
    )
    log.info("  -> parquet %s", parquet_path)
    if write_csv:
        log.info("  -> csv     %s", csv_path)
    return {
        "parquet": parquet_path,
        "csv": csv_path,
        "n_objects": n_written,
        "n_seen": n_seen,
        "n_tracts": n_tracts,
        "n_patches": n_tracts,  # back-compat alias (now counts tracts)
        "attrition": att,
    }


# ---------------------------------------------------------------------------
# Save (in-memory path; kept for small fields)
# ---------------------------------------------------------------------------
def save_catalog(df: pd.DataFrame, out_dir: str, field: str) -> dict[str, str]:
    """Write the catalogue to parquet + csv. Returns the paths written."""
    os.makedirs(out_dir, exist_ok=True)
    safe_field = re.sub(r"[^\w\-]", "_", field)
    base = os.path.join(out_dir, f"objectcat_{safe_field}")
    paths = {"parquet": base + ".parquet", "csv": base + ".csv"}
    df.to_parquet(paths["parquet"], index=False)
    df.to_csv(paths["csv"], index=False)
    log.info("Saved catalogue: %d objects x %d columns", len(df), len(df.columns))
    for kind, path in paths.items():
        log.info("  -> %-7s %s", kind, path)
    return paths


# ---------------------------------------------------------------------------
# Diagnostics (catalogue-derived only, no images)
# ---------------------------------------------------------------------------
def _present(parquet_path: str, columns: list[str]) -> list[str]:
    """Return the subset of *columns* that exist in the parquet schema."""
    import pyarrow.parquet as pq

    names = set(pq.ParquetFile(parquet_path).schema.names)
    return [c for c in columns if c in names]


def mag_histogram_counts(
    parquet_path: str,
    bands: list[str],
    algo: str,
    edges: np.ndarray,
    batch_size: int = 500_000,
) -> dict[str, np.ndarray]:
    """Accumulate per-band magnitude histogram counts by streaming the parquet.

    Reads the file in row batches (never a whole column at once) and adds each
    batch's counts into fixed *edges*. Returns ``{band: counts}`` for the bands
    whose ``{band}_{algo}_mag`` column exists.
    """
    import pyarrow.parquet as pq

    cols = _present(parquet_path, [f"{b}_{algo}_mag" for b in bands])
    if not cols:
        return {}
    counts = {c: np.zeros(len(edges) - 1, dtype=np.int64) for c in cols}
    pf = pq.ParquetFile(parquet_path)
    for batch in pf.iter_batches(columns=cols, batch_size=batch_size):
        d = batch.to_pandas()
        for c in cols:
            v = d[c].to_numpy()
            v = v[np.isfinite(v)]
            if v.size:
                counts[c] += np.histogram(v, bins=edges)[0]
        del d
    return {c.rsplit(f"_{algo}_mag", 1)[0]: counts[c] for c in cols}


def _sample_columns(
    parquet_path: str,
    columns: list[str],
    max_points: int,
    batch_size: int = 500_000,
    seed: int = 0,
) -> "pd.DataFrame | None":
    """Return a bounded random subsample (<= ~max_points rows) of *columns*.

    Streams the parquet in batches and keeps a fixed fraction of each, so peak
    memory is one batch plus the (capped) accumulated sample -- never the whole
    column. Returns ``None`` if any requested column is missing.
    """
    import pyarrow.parquet as pq

    if _present(parquet_path, columns) != columns:
        return None
    pf = pq.ParquetFile(parquet_path)
    total = pf.metadata.num_rows
    frac = 1.0 if total <= max_points else max_points / total
    parts: list[pd.DataFrame] = []
    for batch in pf.iter_batches(columns=columns, batch_size=batch_size):
        d = batch.to_pandas()
        if frac < 1.0:
            d = d.sample(frac=frac, random_state=seed)
        parts.append(d)
    if not parts:
        return None
    return pd.concat(parts, ignore_index=True)


def make_diagnostics_from_parquet(
    parquet_path: str,
    calculators: list[str],
    bands: list[str],
    out_dir: str,
    field: str,
    ref_algo: str = "psf",
    max_scatter: int = 200_000,
) -> None:
    """Memory-safe diagnostics streamed from the parquet file.

    Histograms are accumulated batch-by-batch; scatter panels are drawn from a
    bounded random subsample (``max_scatter`` points). The full catalogue is
    never held in memory -- the on-disk parquet is the backing store.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)
    safe_field = re.sub(r"[^\w\-]", "_", field)
    algo = ref_algo if ref_algo in calculators else calculators[0]
    band_colors = {"u": "purple", "g": "blue", "r": "green", "i": "orange", "z": "red", "y": "brown"}

    def _save(fig, name):
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(out_dir, f"{name}_{safe_field}.{ext}"), bbox_inches="tight")
        plt.close(fig)

    # 1. Magnitude histograms per band (accumulated over batches).
    edges = np.linspace(14.0, 32.0, 181)
    centers = 0.5 * (edges[:-1] + edges[1:])
    counts = mag_histogram_counts(parquet_path, bands, algo, edges)
    if counts:
        fig, ax = plt.subplots(figsize=(7, 5))
        for band, cnt in counts.items():
            ax.step(centers, cnt, where="mid", lw=1.5, color=band_colors.get(band, "gray"), label=f"{band} ({int(cnt.sum())})")
        ax.set_xlabel(f"{algo} AB magnitude")
        ax.set_ylabel("Number of objects")
        ax.set_title(f"{field}: {algo} magnitude distribution")
        ax.legend()
        _save(fig, "mag_hist_by_band")

    # 2. magErr vs mag (r band if present, else first available), subsampled.
    band = next((b for b in (["r"] + bands) if _present(parquet_path, [f"{b}_{algo}_mag"])), None)
    if band is not None:
        sub = _sample_columns(parquet_path, [f"{band}_{algo}_mag", f"{band}_{algo}_magErr"], max_scatter)
        if sub is not None:
            m = sub.iloc[:, 0].to_numpy()
            e = sub.iloc[:, 1].to_numpy()
            ok = np.isfinite(m) & np.isfinite(e)
            fig, ax = plt.subplots(figsize=(7, 5))
            ax.scatter(m[ok], e[ok], s=2, alpha=0.3, color=band_colors.get(band, "gray"))
            ax.set_yscale("log")
            ax.set_xlabel(f"{band} {algo} AB magnitude")
            ax.set_ylabel(f"{band} {algo} magnitude error")
            ax.set_title(f"{field}: photometric error vs magnitude ({band} {algo}, <= {max_scatter} pts)")
            _save(fig, "magerr_vs_mag")
            del sub

    # 3. Colour-magnitude (g-r vs r), subsampled.
    sub = _sample_columns(parquet_path, [f"g_{algo}_mag", f"r_{algo}_mag"], max_scatter)
    if sub is not None:
        g = sub[f"g_{algo}_mag"].to_numpy()
        r = sub[f"r_{algo}_mag"].to_numpy()
        ok = np.isfinite(g) & np.isfinite(r)
        fig, ax = plt.subplots(figsize=(6, 6))
        ax.scatter(r[ok], (g - r)[ok], s=2, alpha=0.3, color="k")
        ax.set_xlabel(f"r ({algo}) AB mag")
        ax.set_ylabel(f"g - r ({algo})")
        ax.set_ylim(-1, 3)
        ax.set_title(f"{field}: colour-magnitude ({algo}, <= {max_scatter} pts)")
        _save(fig, "colour_magnitude_gr")
        del sub

    # 4. Sky distribution, subsampled.
    sub = _sample_columns(parquet_path, ["coord_ra", "coord_dec"], max_scatter)
    if sub is not None:
        fig, ax = plt.subplots(figsize=(6, 6))
        ax.scatter(sub["coord_ra"], sub["coord_dec"], s=1, alpha=0.3, color="navy")
        ax.set_xlabel("RA [deg]")
        ax.set_ylabel("Dec [deg]")
        ax.set_aspect("equal", adjustable="datalim")
        ax.invert_xaxis()
        ax.set_title(f"{field}: object sky positions (<= {max_scatter} pts)")
        _save(fig, "sky_positions")
        del sub

    log.info("Diagnostic figures written to %s/", out_dir)


def make_diagnostics(
    df: pd.DataFrame,
    calculators: list[str],
    bands: list[str],
    out_dir: str,
    field: str,
    ref_algo: str = "psf",
) -> None:
    """Save a few catalogue-derived diagnostic figures.

    Uses ``ref_algo`` (default 'psf') for the summary panels, falling back to the
    first available calculator if 'psf' is not present.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)
    safe_field = re.sub(r"[^\w\-]", "_", field)
    algo = ref_algo if ref_algo in calculators else calculators[0]

    band_colors = {"u": "purple", "g": "blue", "r": "green", "i": "orange", "z": "red", "y": "brown"}

    def _save(fig, name):
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(out_dir, f"{name}_{safe_field}.{ext}"), bbox_inches="tight")
        plt.close(fig)

    # 1. Magnitude histograms per band, for the reference calculator.
    fig, ax = plt.subplots(figsize=(7, 5))
    for band in bands:
        col = f"{band}_{algo}_mag"
        if col not in df.columns:
            continue
        vals = df[col].to_numpy()
        vals = vals[np.isfinite(vals)]
        if vals.size:
            ax.hist(vals, bins=60, histtype="step", lw=1.5, color=band_colors.get(band, "gray"), label=f"{band} ({vals.size})")
    ax.set_xlabel(f"{algo} AB magnitude")
    ax.set_ylabel("Number of objects")
    ax.set_title(f"{field}: {algo} magnitude distribution")
    ax.legend()
    _save(fig, "mag_hist_by_band")

    # 2. magErr vs mag for the reference calculator (r band if present).
    band = "r" if f"r_{algo}_mag" in df.columns else next((b for b in bands if f"{b}_{algo}_mag" in df.columns), None)
    if band is not None:
        m = df[f"{band}_{algo}_mag"].to_numpy()
        e = df[f"{band}_{algo}_magErr"].to_numpy()
        ok = np.isfinite(m) & np.isfinite(e)
        fig, ax = plt.subplots(figsize=(7, 5))
        ax.scatter(m[ok], e[ok], s=2, alpha=0.3, color=band_colors.get(band, "gray"))
        ax.set_yscale("log")
        ax.set_xlabel(f"{band} {algo} AB magnitude")
        ax.set_ylabel(f"{band} {algo} magnitude error")
        ax.set_title(f"{field}: photometric error vs magnitude ({band} {algo})")
        _save(fig, "magerr_vs_mag")

    # 3. Colour-magnitude (g-r vs r) for the reference calculator, if available.
    if all(f"{b}_{algo}_mag" in df.columns for b in ("g", "r")):
        g = df[f"g_{algo}_mag"].to_numpy()
        r = df[f"r_{algo}_mag"].to_numpy()
        ok = np.isfinite(g) & np.isfinite(r)
        fig, ax = plt.subplots(figsize=(6, 6))
        ax.scatter(r[ok], (g - r)[ok], s=2, alpha=0.3, color="k")
        ax.set_xlabel(f"r ({algo}) AB mag")
        ax.set_ylabel(f"g - r ({algo})")
        ax.set_ylim(-1, 3)
        ax.set_title(f"{field}: colour-magnitude ({algo})")
        _save(fig, "colour_magnitude_gr")

    # 4. Sky distribution of the objects.
    if {"coord_ra", "coord_dec"}.issubset(df.columns):
        fig, ax = plt.subplots(figsize=(6, 6))
        ax.scatter(df["coord_ra"], df["coord_dec"], s=1, alpha=0.3, color="navy")
        ax.set_xlabel("RA [deg]")
        ax.set_ylabel("Dec [deg]")
        ax.set_aspect("equal", adjustable="datalim")
        ax.invert_xaxis()
        ax.set_title(f"{field}: object sky positions ({len(df)} objects)")
        _save(fig, "sky_positions")

    log.info("Diagnostic figures written to %s/", out_dir)
