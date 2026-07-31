#!/usr/bin/env python
"""
libObjectCatalogTAP.py
======================
eDP2 coadd object magnitude catalogue via the Rubin Science Platform **TAP**
service (ADQL), the recommended path for Early Data Preview 2.

Why TAP for eDP2
----------------
The published ``dp2.Object`` catalogue is already consolidated and
**deduplicated** (primary-only: no ``detect_isPrimary`` needed, no patch/tract
overlaps). Doing the selection in ADQL means the cuts (magnitude, S/N, quality
flags, star/galaxy, sky cone) run **server-side**, so only the objects you want
are transferred — no 16 GB / multi-GB downloads, and it runs equally well in an
RSP notebook or locally with a token (``pyvo`` + an RSP token).

Fluxes are stored in nanojansky; magnitudes are converted client-side with the
same convention as the Butler notebook (``m = -2.5*log10(f_nJy) + 31.4``) so the
two catalogues are directly comparable. To keep the WHERE clause independent of
any server SQL function, the magnitude and S/N cuts are expressed in **flux
space** (mag ↔ flux is monotonic), so no ``scisql_*`` UDF is required.

Author: Corentin Ravoux (with Claude Code)
Created: 2026-07-20
"""

from __future__ import annotations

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
log = logging.getLogger("libObjectCatalogTAP")

# AB magnitude zero-point for fluxes in nanojansky: m = -2.5*log10(f_nJy) + 31.4.
AB_ZP_NJY = 31.4

ID_COLUMNS = ["objectId", "coord_ra", "coord_dec", "tract", "patch"]

# Major estimators. Note dp2.Object has no Sersic flux, so it is not a default
# here (unlike the Butler path); GaaP 1.0" is the recommended colour flux.
DEFAULT_CALCULATORS = ["psf", "cModel", "kron", "gaap1p0"]

# Estimators for which the catalogue provides AB magnitude columns
# (<band>_psfMag, <band>_cModelMag). For these the cut and the output use the
# catalogue Mag/MagErr directly; other estimators are converted from flux.
MAG_ESTIMATORS = {"psf", "cModel"}

# DP1/DP2-recommended base quality flags (True/1 = bad -> require = 0), band-prefixed.
DEFAULT_QUALITY_FLAGS = [
    "psfFlux_flag",
    "pixelFlags_saturatedCenter",
    "pixelFlags_crCenter",
    "pixelFlags_interpolatedCenter",
    "pixelFlags_bad",
    "pixelFlags_sensor_edgeCenter",
    "invalidPsfFlag",
]


def algo_flag_name(algo: str) -> str:
    """Measurement-failure flag suffix for an estimator (see the Butler lib)."""
    if algo == "psf":
        return "psfFlux_flag"
    if algo == "cModel":
        return "cModel_flag"
    if algo == "kron":
        return "kronFlux_flag"
    if algo.startswith("gaap"):
        return "gaapFlux_flag"
    return f"{algo}Flux_flag"


def mag_to_flux_njy(mag: float) -> float:
    """Inverse of the AB conversion: nanojansky flux for a given AB magnitude."""
    return 10.0 ** ((AB_ZP_NJY - mag) / 2.5)


def build_object_query(
    ra_deg: float,
    dec_deg: float,
    radius_deg: float,
    bands: list[str],
    calculators: list[str],
    *,
    select_band: str = "i",
    select_algo: str = "cModel",
    mag_min: "float | None" = None,
    mag_max: "float | None" = None,
    max_magerr: "float | None" = None,
    quality_flags: "list[str] | None" = None,
    reject_select_algo_flag: bool = True,
    extendedness: "str | None" = None,
    table: str = "dp2.Object",
    maxrec: "int | None" = None,
) -> str:
    """Return the ADQL selecting cleaned objects with fluxes in a cone.

    All cuts are applied server-side. Magnitude and S/N cuts are translated into
    flux thresholds on ``{select_band}_{select_algo}Flux`` so no server SQL
    function is needed. Star/galaxy: ``extendedness`` in {None, "star", "galaxy"}.
    """
    # SELECT: ids + per (band, estimator) flux+error, the catalogue Mag/MagErr
    # where they exist (psf, cModel), and the per-band input visit count.
    cols = list(ID_COLUMNS)
    for b in bands:
        for a in calculators:
            cols.append(f"{b}_{a}Flux")
            cols.append(f"{b}_{a}FluxErr")
            if a in MAG_ESTIMATORS:
                cols.append(f"{b}_{a}Mag")
                cols.append(f"{b}_{a}MagErr")
        cols.append(f"{b}_inputCount")
    select = "SELECT " + (f"TOP {maxrec} " if maxrec else "") + ", ".join(cols)

    # WHERE: cone + quality flags + extendedness + flux-space mag/SN cuts.
    where = [
        f"CONTAINS(POINT('ICRS', coord_ra, coord_dec), "
        f"CIRCLE('ICRS', {ra_deg:.6f}, {dec_deg:.6f}, {radius_deg:.6f})) = 1"
    ]

    flags = DEFAULT_QUALITY_FLAGS if quality_flags is None else quality_flags
    flag_cols = [f"{select_band}_{f}" for f in flags]
    if reject_select_algo_flag:
        flag_cols.append(f"{select_band}_{algo_flag_name(select_algo)}")
    for fc in dict.fromkeys(flag_cols):  # dedupe, keep order
        where.append(f"{fc} = 0")

    if extendedness in ("star", "galaxy"):
        where.append(f"{select_band}_extendedness = {0 if extendedness == 'star' else 1}")

    # Magnitude / S-N cuts. When the selection estimator has a catalogue Mag
    # column (psf, cModel) cut on it directly; otherwise translate to flux space
    # (mag <-> flux is monotonic) so no server function is needed.
    sel_flux = f"{select_band}_{select_algo}Flux"
    sel_err = f"{select_band}_{select_algo}FluxErr"
    sel_mag = f"{select_band}_{select_algo}Mag"
    sel_magerr = f"{select_band}_{select_algo}MagErr"
    use_mag = select_algo in MAG_ESTIMATORS
    if mag_max is not None:
        where.append(f"{sel_mag} <= {mag_max}" if use_mag else f"{sel_flux} >= {mag_to_flux_njy(mag_max):.6g}")
    if mag_min is not None:
        where.append(f"{sel_mag} >= {mag_min}" if use_mag else f"{sel_flux} <= {mag_to_flux_njy(mag_min):.6g}")
    if max_magerr is not None:
        where.append(
            f"{sel_magerr} <= {max_magerr}" if use_mag else f"{sel_flux} >= {1.0857 / max_magerr:.4f} * {sel_err}"
        )

    adql = f"{select}\nFROM {table}\nWHERE " + "\n  AND ".join(where)
    return adql


def to_magnitudes(
    df: pd.DataFrame,
    bands: list[str],
    calculators: list[str],
    keep_fluxes: bool = False,
) -> pd.DataFrame:
    """Convert the returned nanojansky fluxes to AB mag + error, client-side.

    Adds ``{band}_{algo}_mag`` / ``_magErr``; drops the raw flux columns unless
    ``keep_fluxes``. flux <= 0 or non-finite -> NaN.
    """
    ordered = [c for c in ID_COLUMNS if c in df.columns]
    for b in bands:
        for a in calculators:
            out_m, out_e = f"{b}_{a}_mag", f"{b}_{a}_magErr"
            cat_m, cat_e = f"{b}_{a}Mag", f"{b}_{a}MagErr"
            fcol, ecol = f"{b}_{a}Flux", f"{b}_{a}FluxErr"
            if cat_m in df.columns:
                # authoritative catalogue magnitude (psf, cModel)
                df[out_m] = df[cat_m].to_numpy(dtype=float).astype(np.float32)
                if cat_e in df.columns:
                    df[out_e] = df[cat_e].to_numpy(dtype=float).astype(np.float32)
                else:
                    df[out_e] = np.nan
            elif fcol in df.columns and ecol in df.columns:
                # compute from nanojansky flux (kron, gaap, ...)
                f = df[fcol].to_numpy(dtype=float)
                e = df[ecol].to_numpy(dtype=float)
                good = np.isfinite(f) & (f > 0)
                mag = np.full(f.shape, np.nan)
                mag[good] = -2.5 * np.log10(f[good]) + AB_ZP_NJY
                magerr = np.full(f.shape, np.nan)
                ge = good & np.isfinite(e)
                magerr[ge] = (2.5 / np.log(10.0)) * e[ge] / f[ge]
                df[out_m] = mag.astype(np.float32)
                df[out_e] = magerr.astype(np.float32)
            else:
                continue
            ordered += [out_m, out_e]
            if keep_fluxes and fcol in df.columns:
                ordered += [fcol, ecol]
        ic = f"{b}_inputCount"  # per-band number of input visits/images
        if ic in df.columns:
            ordered.append(ic)
    return df[ordered]


def run_query(service, adql: str, maxrec: "int | None" = None) -> pd.DataFrame:
    """Run an ADQL query on a TAP *service* and return a pandas DataFrame."""
    log.info("Submitting ADQL query (%d chars)...", len(adql))
    job = service.search(adql, maxrec=maxrec) if maxrec else service.search(adql)
    df = job.to_table().to_pandas()
    log.info("Returned %d rows x %d columns", len(df), len(df.columns))
    return df


def save_catalog(df: pd.DataFrame, out_dir: str, field: str, write_csv: bool = False) -> dict:
    """Write the catalogue to parquet (+ optional csv)."""
    os.makedirs(out_dir, exist_ok=True)
    safe = re.sub(r"[^\w\-]", "_", field)
    base = os.path.join(out_dir, f"objectcat_{safe}_edp2_tap")
    paths = {"parquet": base + ".parquet", "csv": base + ".csv" if write_csv else None}
    df.to_parquet(paths["parquet"], index=False)
    if write_csv:
        df.to_csv(paths["csv"], index=False)
    log.info("Saved %d objects x %d columns -> %s", len(df), len(df.columns), paths["parquet"])
    return paths


def make_diagnostics(df: pd.DataFrame, calculators: list[str], bands: list[str], out_dir: str, field: str, ref_algo: str = "cModel") -> None:
    """Catalogue-derived diagnostic figures (the result already fits in memory)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)
    safe = re.sub(r"[^\w\-]", "_", field)
    algo = ref_algo if ref_algo in calculators else calculators[0]
    colors = {"u": "purple", "g": "blue", "r": "green", "i": "orange", "z": "red", "y": "brown"}

    def _save(fig, name):
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(out_dir, f"{name}_{safe}.{ext}"), bbox_inches="tight")
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 5))
    for b in bands:
        col = f"{b}_{algo}_mag"
        if col not in df.columns:
            continue
        v = df[col].to_numpy()
        v = v[np.isfinite(v)]
        if v.size:
            ax.hist(v, bins=60, histtype="step", lw=1.5, color=colors.get(b, "gray"), label=f"{b} ({v.size})")
    ax.set_xlabel(f"{algo} AB magnitude")
    ax.set_ylabel("Number of objects")
    ax.set_title(f"{field} (eDP2 TAP): {algo} magnitude distribution")
    ax.legend()
    _save(fig, "edp2_mag_hist_by_band")

    if all(f"{b}_{algo}_mag" in df.columns for b in ("g", "r")):
        g = df[f"g_{algo}_mag"].to_numpy()
        r = df[f"r_{algo}_mag"].to_numpy()
        ok = np.isfinite(g) & np.isfinite(r)
        fig, ax = plt.subplots(figsize=(6, 6))
        ax.scatter(r[ok], (g - r)[ok], s=2, alpha=0.3, color="k")
        ax.set_xlabel(f"r ({algo}) AB mag")
        ax.set_ylabel(f"g - r ({algo})")
        ax.set_ylim(-1, 3)
        ax.set_title(f"{field} (eDP2 TAP): colour-magnitude ({algo})")
        _save(fig, "edp2_colour_magnitude_gr")

    log.info("Diagnostic figures written to %s/", out_dir)
