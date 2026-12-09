"""marea.py: the MAREA elevation map of one estuary.

MAREA (Mudflat Altimetry via Remotely-Estimated tides from the Archive) turns the
Sentinel-2 wet/dry record of every intertidal pixel into an elevation, using the
tide level at the mouth read with a delay that grows inland.

The steps, in the order notebook 02 runs them:

1. ``extract``: the intertidal mask (pixels wet in 10-90 % of more than 30 clear
   looks) and the NDWI and clear-look record of every mask pixel;
2. ``record_arrays``: the scenes of the record and their overpass instants;
3. ``mouth_distance``: the distance of every mask pixel from the mouth, through water;
4. ``delay_bank`` and ``fit_section_delays``: the delay of each 3 km section, by a
   profiled Bernoulli likelihood, with a scene-bootstrap interval;
5. ``pixel_delays``: the delay of every pixel, from the smoothed section profile;
6. ``invert_with_delays``: the elevation (V0, the midpoint of the fitted NDWI curve)
   with the quality rule, and ``reading_at_ndwi_zero``: the MAREA-0 reading.

``reconstruct`` runs steps 2-6 in one call.

Known behaviours, kept on purpose so that every number equals the 2026-11-23
production:

- the clear looks of the method are the SCL classes ``CLEAR = (4, 5, 6, 7)``
  (vegetation, bare soil, water, unclassified); the scene screening of
  ``pyintertidal.water`` uses another set, (4, 5, 6, 12);
- the mask pass counts a look as wet when (B03 - B08) / max(B03 + B08, 1) > 0, while
  the NDWI series is (B03 - B08) / (B03 + B08); the two differ where B03 + B08 < 1;
- an NDWI that is NaN on a clear look becomes 0 before the inversion;
- a pixel without a water path to the mouth (NaN distance) gets delay 0;
- an elevation is kept only with at least ``QUALITY_MIN_BRACKET`` = 3 clear looks with
  the level below it and 3 above it.
"""

from __future__ import annotations

import json
import os
import time

import numpy as np

from . import geometry
from . import tide_estimators as te
from .elevation import _fit_block

#: The widths sigma (m) of the per-pixel NDWI curve tried by the inversion.
SG_GRID = (0.03, 0.06, 0.1, 0.15, 0.22, 0.32, 0.45, 0.65)
#: SCL classes that count as a clear look in the method (see the module docstring).
CLEAR = (4, 5, 6, 7)
#: Dates read per block while streaming the cube in ``extract``.
T_CHUNK = 40
#: The quality rule: clear looks needed with the level below and above an elevation.
QUALITY_MIN_BRACKET = 3
#: The delays of the tide bank (min): -45 to 180 in 15-min steps. A bank of
#: 300 min (very long estuaries) comes from ``delay_bank(300)``.
BANK_TAUS = [-45.0, -30.0, -15.0, 0.0, 15.0, 30.0, 45.0, 60.0,
             75.0, 90.0, 105.0, 120.0, 135.0, 150.0, 165.0, 180.0]
#: The bounds of the fitted delay (min), the ends of ``BANK_TAUS``.
TAU_BOUNDS = (-45.0, 180.0)
#: The delay-fit settings file (keys: seed, sigma0_m, sigma_perfil_m, z_puntos, max_px_banda).
M2_CONFIG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                         "configs", "m2.yaml")


def extract(cube):
    """The intertidal mask of a cube and the NDWI record of its pixels.

    Two streaming passes over the cube, ``T_CHUNK`` dates at a time.

    Pass 1 counts, for every pixel, its clear looks (SCL in ``CLEAR``) and its wet
    clear looks ((B03 - B08) / max(B03 + B08, 1) > 0). A pixel with more than 30 clear
    looks is intertidal when it is wet in more than 10 % and less than 90 % of them, and
    permanent sea when it is wet in at least 90 %.

    Pass 2 reads, for every intertidal pixel and every date, the NDWI
    (B03 - B08) / (B03 + B08) (NaN where B03 + B08 = 0 or a band is missing) and whether
    the look is clear.

    Parameters
    ----------
    cube : pyintertidal.zarr_cube.ZarrCube
        Any object with ``dates``, ``shape``, ``grid``, ``stream(chunk)`` and
        (optionally) ``crs_wkt``. The bands B03, B08 (reflectance x 10000) and SCL
        come from ``stream`` as floats with NaN for no data.

    Returns
    -------
    dict with
        Y : float32 (dates, pixels), the NDWI of each mask pixel at each date;
        C : bool (dates, pixels), True for a clear look;
        keep : int64 (pixels,), the flat indices (row * cols + col) of the mask pixels;
        dates : str array 'YYYY-MM-DD' (dates,);
        shape : (rows, cols) of the grid;
        sea, inter : bool (rows, cols), permanent sea and the intertidal mask;
        bbox : the grid's extent in degrees (west, south, east, north, crs);
        crs_wkt : the grid's coordinate system as WKT.
    """
    import pyproj

    n_dates = len(cube.dates)
    rows_total, cols_total = cube.shape
    dates = np.array([str(day) for day in cube.dates])

    # pass 1: wet and clear counts per pixel
    wet_count = np.zeros((rows_total, cols_total), np.int32)
    clear_count = np.zeros((rows_total, cols_total), np.int32)
    for block, bands in cube.stream(T_CHUNK):
        green = np.asarray(bands["B03"]).astype(np.float32)
        nir = np.asarray(bands["B08"]).astype(np.float32)
        clear = np.isin(bands["SCL"], CLEAR)                   # NaN SCL is never clear
        with np.errstate(invalid="ignore", divide="ignore"):
            # the denominator is floored at 1, so a dark look (B03 + B08 < 1) is wet
            # only when B03 > B08 by the plain difference
            wet = clear & ((green - nir) / np.maximum(green + nir, 1) > 0)
        wet_count += wet.sum(axis=0, dtype=np.int32)
        clear_count += clear.sum(axis=0, dtype=np.int32)
    wet_fraction = np.where(clear_count > 30, wet_count / np.maximum(clear_count, 1), np.nan)
    inter = np.isfinite(wet_fraction) & (wet_fraction > 0.10) & (wet_fraction < 0.90)
    sea = np.isfinite(wet_fraction) & (wet_fraction >= 0.90)
    keep = np.where(inter.ravel())[0]
    rows, cols = keep // cols_total, keep % cols_total

    # pass 2: the NDWI and the clear flag of every mask pixel at every date
    Y = np.full((n_dates, len(keep)), np.nan, np.float32)
    C = np.zeros((n_dates, len(keep)), bool)
    for block, bands in cube.stream(T_CHUNK):
        green = np.asarray(bands["B03"]).astype(np.float32)
        nir = np.asarray(bands["B08"]).astype(np.float32)
        clear = np.isin(bands["SCL"], CLEAR)
        with np.errstate(invalid="ignore", divide="ignore"):
            ndwi = np.where(green + nir != 0, (green - nir) / (green + nir), np.nan)
        Y[block] = ndwi[:, rows, cols]
        C[block] = clear[:, rows, cols]

    # the coordinate system and the extent in degrees
    transform, crs = cube.grid
    wkt = getattr(cube, "crs_wkt", None) or crs.to_wkt()
    crs_cube = pyproj.CRS.from_wkt(wkt)
    to_degrees = pyproj.Transformer.from_crs(crs_cube, 4326, always_xy=True)
    # the outermost pixel centres, as the netCDF coordinates gave them
    x_centres = [transform.c + 0.5 * transform.a, transform.c + (cols_total - 0.5) * transform.a]
    y_centres = [transform.f + (rows_total - 0.5) * transform.e, transform.f + 0.5 * transform.e]
    lons, lats = to_degrees.transform(x_centres, y_centres)
    bbox = {"west": float(min(lons)), "south": float(min(lats)),
            "east": float(max(lons)), "north": float(max(lats)), "crs": "EPSG:4326"}
    return dict(Y=Y, C=C, keep=keep, dates=dates, shape=(rows_total, cols_total), sea=sea,
                inter=inter, bbox=bbox, crs_wkt=str(crs_cube.to_wkt()))


def invert_series(Y, C, h, lo=None, hi=None, mu_points=50, chunk=4000, min_obs=8,
                  min_b=0.15, max_b=2.5, max_a=2.5, min_bracket=0, return_amplitudes=False):
    """The elevation of every pixel from its NDWI series and a level series.

    Each pixel's NDWI is fitted by NDWI(h) = a + b * Phi((h - z) / sigma), Phi the
    standard normal distribution function: z on ``mu_points`` levels between ``lo`` and
    ``hi``, sigma in ``SG_GRID``, a and b by closed-form least squares
    (``elevation._fit_block``), ``chunk`` pixels at a time. The fit is kept when the pixel
    has at least ``min_obs`` clear looks, ``min_b`` < b < ``max_b`` and |a| < ``max_a``,
    and, with ``min_bracket`` > 0 (the quality rule), at least ``min_bracket`` clear looks
    with the level below z and as many above it.

    Parameters
    ----------
    Y : (dates, pixels) NDWI, no NaN (the caller sets NaN to 0).
    C : (dates, pixels) clear flags (bool or 0/1 float).
    h : (dates,) level at each look (m).
    lo, hi : the range of the z grid (m); default the range of ``h``.
    return_amplitudes : also return the fitted a and b (before the guards).

    Returns
    -------
    (z, sigma) in m, NaN where the fit is rejected; with ``return_amplitudes``,
    (z, sigma, a, b), a and b being the fit's values for every pixel.
    """
    lo = float(np.min(h)) if lo is None else lo
    hi = float(np.max(h)) if hi is None else hi
    n_pixels = Y.shape[1]
    z = np.full(n_pixels, np.nan)
    sigma = np.full(n_pixels, np.nan)
    offset = np.full(n_pixels, np.nan)
    amplitude = np.full(n_pixels, np.nan)
    level_grid = np.linspace(lo, hi, mu_points)
    for start in range(0, n_pixels, chunk):
        part = slice(start, min(start + chunk, n_pixels))
        a, b, mu, sg, _, n_obs = _fit_block(np.asarray(Y[:, part], np.float64),
                                            np.asarray(C[:, part], np.float64),
                                            h, level_grid, SG_GRID)
        ok = (n_obs >= min_obs) & (b > min_b) & (b < max_b) & (np.abs(a) < max_a)
        if min_bracket:
            clear = np.asarray(C[:, part]) > 0
            levels = np.asarray(h, float)[:, None]
            below = (clear & (levels < mu[None, :])).sum(axis=0)
            above = (clear & (levels > mu[None, :])).sum(axis=0)
            ok &= (below >= min_bracket) & (above >= min_bracket)
        z[part] = np.where(ok, mu, np.nan)
        sigma[part] = np.where(ok, sg, np.nan)
        offset[part], amplitude[part] = a, b
    if return_amplitudes:
        return z, sigma, offset, amplitude
    return z, sigma


def reading_at_ndwi_zero(z, sigma, a, b):
    """MAREA-0: the level where a pixel's fitted NDWI curve crosses NDWI = 0 (m).

    With NDWI(h) = a + b * Phi((h - z) / sigma), the crossing is
    h0 = z + sigma * Phi^-1(-a / b). It exists only where the curve crosses 0, that is
    where 0 < -a / b < 1, and only where z (V0) exists. This is the reading of
    validation amendment 27 bis (notebooks/validation/v3_common_threshold_4m.ipynb,
    ``lecturas``), the common NDWI = 0 reading of the validations.

    Inputs are per pixel (m for z and sigma; a and b in NDWI units). Returns h0, NaN
    where there is no crossing.
    """
    from scipy.special import ndtri

    z, sigma, a, b = (np.asarray(v, float) for v in (z, sigma, a, b))
    with np.errstate(invalid="ignore", divide="ignore"):
        quantile = -a / b                          # Phi((h0 - z) / sigma) at the crossing
    crosses = np.isfinite(z) & np.isfinite(quantile) & (quantile > 0) & (quantile < 1)
    h0 = np.full(len(z), np.nan)
    h0[crosses] = z[crosses] + sigma[crosses] * ndtri(quantile[crosses])
    return h0


def delay_taus(max_delay_min=TAU_BOUNDS[1]):
    """The delays of the tide bank (min): -45 to ``max_delay_min`` in 15-min steps.

    180 gives ``BANK_TAUS``; 300 is the bank used for very long estuaries.
    """
    return [float(tau) for tau in np.arange(-45.0, float(max_delay_min) + 1.0, 15.0)]


def record_arrays(extraction, overpass_times, min_scenes=80):
    """The record of the method: the scenes with an overpass time, as arrays.

    Parameters
    ----------
    extraction : the dict of ``extract`` (rows already limited to the record's scenes).
    overpass_times : {date 'YYYY-MM-DD': timestamp} of the acquisitions.
    min_scenes : the least number of scenes with an overpass time.

    Returns
    -------
    dict with have (bool per extraction date), t_real (naive UTC DatetimeIndex),
    Y (float64, NaN set to 0), C (float64 0/1), wet (bool: clear and NDWI > 0); or None
    when fewer than ``min_scenes`` scenes have an overpass time.
    """
    import pandas as pd

    times = {str(day): pd.Timestamp(t).to_pydatetime() for day, t in dict(overpass_times).items()}
    have = np.array([day in times for day in extraction["dates"]])
    if have.sum() < min_scenes:
        return None
    t_real = pd.DatetimeIndex(pd.to_datetime(
        [times[day] for day in extraction["dates"][have]])).tz_localize(None)
    # a NaN NDWI on a clear look becomes 0 (a known behaviour, see the module docstring)
    Y = np.nan_to_num(extraction["Y"][have], nan=0.0).astype(np.float64)
    C = (extraction["C"][have]).astype(np.float64)
    wet = (C > 0) & (Y > 0)
    return dict(have=have, t_real=t_real, Y=Y, C=C, wet=wet)


def mouth_distance(sea, inter, keep, mouth_side="any", pixel_m=10.0):
    """The distance (km) of every mask pixel from the mouth, through water.

    The mouth is the permanent sea on the image edge(s) ``mouth_side``
    (``geometry.mouth_seeds``); the distance travels through sea and intertidal pixels
    (``geometry.along_distance``). NaN for a pixel without a water path to the mouth,
    and for every pixel when the sea does not touch the chosen edge.
    """
    try:
        seeds = geometry.mouth_seeds(sea, side=mouth_side)
        distance_m = geometry.along_distance(sea | inter, seeds, pixel_m)
        return distance_m.ravel()[keep] / 1000.0
    except ValueError:
        return np.full(len(keep), np.nan)


def delay_bank(boundary, t_real, taus):
    """The tide bank: the boundary level read ``tau`` minutes earlier, for each tau (min).

    Returns a ``tide_estimators.ShiftBank`` (levels in m, one row per tau).
    """
    import pandas as pd

    return te.ShiftBank(taus, [np.asarray(boundary.levels(t_real - pd.Timedelta(minutes=tau)), float)
                               for tau in taus])


def load_delay_settings(path=M2_CONFIG):
    """The delay-fit settings of configs/m2.yaml as a dict (see that file)."""
    import yaml

    with open(path, encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def fit_section_delays(wet, clear, bank, s_km, band_km=3.0, min_px_band=500, n_boot=30,
                       tau_bounds=TAU_BOUNDS, settings=None, verbose=True):
    """The delay of each section along the estuary, with its bootstrap interval.

    Sections are ``band_km`` long along the mouth distance and hold at least
    ``min_px_band`` pixels (``te.make_bands_fixed``). The delays are fitted by the
    profiled Bernoulli likelihood (``te.m2a_rasch``), monotone inland, from 0 at the mouth
    section; ``n_boot`` scene resamples (``te.bootstrap_lags``) give the 95 % interval.
    Sections exist only when more than 5,000 pixels have a distance; otherwise there is
    one section with delay 0. Negative delays are clipped to 0 (a delay is a propagation
    time and cannot be negative).

    Parameters
    ----------
    wet, clear : bool (scenes, pixels).
    bank : te.ShiftBank of the boundary.
    s_km : (pixels,) distance from the mouth (km), NaN without a water path.
    settings : the dict of configs/m2.yaml (read when None).

    Returns
    -------
    dict with centres_km, section (int per pixel), tau_fit_min, tau_used_min, tau_lo_min,
    tau_hi_min (per section) and tau_boot_min ((n_boot, sections) or None).
    """
    n_pixels = wet.shape[1]
    if np.isfinite(s_km).sum() > 5000:
        settings = load_delay_settings() if settings is None else settings
        _, centres, section = te.make_bands_fixed(s_km, band_km, min_px_band)
        n_sections = len(centres)
        fit_options = dict(sigma0=settings["sigma0_m"], sg_grid=tuple(settings["sigma_perfil_m"]),
                           tau_bounds=tau_bounds, z_points=settings["z_puntos"],
                           max_px_band=settings["max_px_banda"]["m2a"])
        fit = te.m2a_rasch(wet, clear, bank, section, centres, n_sections,
                           rng=np.random.default_rng(settings["seed"] + 31), **fit_options)
        tau_fit = np.asarray(fit["tau"], float)
        if n_boot:
            started = time.time()
            # the bootstrap uses at most 600 pixels per section
            boot = te.bootstrap_lags(wet, clear, bank, section, centres, n_sections,
                                     n_boot=n_boot, seed=settings["seed"],
                                     **{**fit_options, "max_px_band": 600})
            tau_lo = np.nanpercentile(boot, 2.5, axis=0)
            tau_hi = np.nanpercentile(boot, 97.5, axis=0)
            if verbose:
                print(f"bootstrap of {n_boot} scene resamples [{time.time() - started:.0f} s]", flush=True)
        else:
            boot = None
            tau_lo = tau_hi = np.full(n_sections, np.nan)
    else:
        # no usable mouth distance: one section, no delay
        centres = np.array([0.0])
        section = np.zeros(n_pixels, int)
        tau_fit = np.array([0.0])
        boot = None
        tau_lo = tau_hi = np.array([np.nan])
    # a fitted delay of exactly 0 (or -0) is written as +0, as the production did
    tau_used = np.where(np.abs(tau_fit) > 0.0, tau_fit, 0.0)
    # causality: a negative section delay is clipped to 0, section by section
    tau_used = np.where(tau_used < 0, 0.0, tau_used)
    return dict(centres_km=np.asarray(centres, float), section=section, tau_fit_min=tau_fit,
                tau_used_min=tau_used, tau_lo_min=np.asarray(tau_lo, float),
                tau_hi_min=np.asarray(tau_hi, float), tau_boot_min=boot,
                clipped=bool((tau_fit < 0).any()))


def pixel_delays(centres_km, tau_used_min, s_km, band_km=3.0):
    """The delay of every pixel (whole minutes).

    The section delays, anchored at 0 at the mouth, are smoothed along the mouth
    distance with a Gaussian kernel of width ``band_km`` and kept monotone
    (``te.smooth_lag_profile``), then rounded to the minute. A pixel without a mouth
    distance gets 0 (a known behaviour, see the module docstring); with a single section
    every pixel gets 0.
    """
    if len(centres_km) > 1:
        tau_px = te.smooth_lag_profile(centres_km, tau_used_min, s_km, bandwidth_km=band_km)
    else:
        tau_px = np.zeros(len(s_km))
    return np.where(np.isfinite(tau_px), np.round(tau_px), 0.0)


def invert_with_delays(Y, C, boundary, t_real, tau_px, lo, hi, min_bracket=QUALITY_MIN_BRACKET):
    """V0: the elevation of every pixel with the level read at its own delay.

    Pixels sharing a (whole-minute) delay share the level series
    ``boundary.levels(t_real - delay)``; the level of delay 0 is the boundary at the
    overpass. Each group is inverted by ``invert_series`` on the z grid [lo, hi] (the
    record's level range at delay 0) with the quality rule.

    Returns (z, sigma, a, b) per pixel: z and sigma in m (NaN where rejected), a and b
    the fitted offset and amplitude of the NDWI curve.
    """
    import pandas as pd

    n_pixels = Y.shape[1]
    z, sigma, a, b = (np.full(n_pixels, np.nan) for _ in range(4))
    level_at_overpass = np.asarray(boundary.levels(t_real), float)
    for tau in np.unique(tau_px):
        cols = np.where(tau_px == tau)[0]
        if not tau:
            levels = level_at_overpass
        else:
            # the exact shifted level, not the bank's interpolation between 15-min shifts
            levels = np.asarray(boundary.levels(t_real - pd.Timedelta(minutes=float(tau))), float)
        z[cols], sigma[cols], a[cols], b[cols] = invert_series(
            Y[:, cols], C[:, cols], levels, lo, hi, min_bracket=min_bracket, return_amplitudes=True)
    return z, sigma, a, b


def reconstruct(cube, boundary, extraction, overpass_times, mouth_side="any", pixel_m=10.0,
                band_km=3.0, min_px_band=500, n_boot=30, min_scenes=80, max_delay_min=180,
                quality_min_bracket=QUALITY_MIN_BRACKET, verbose=True):
    """The whole MAREA map of one estuary in one call (steps 2-6 of the module docstring).

    Parameters
    ----------
    cube : the ZarrCube the extraction came from (only its fingerprint is used).
    boundary : the tide at the mouth, any object with ``levels(times)`` in m.
    extraction : the dict of ``extract``, its rows limited to the record's scenes.
    overpass_times : {date: timestamp} of the acquisitions.
    mouth_side : the image edge(s) that hold the sea ("north", "west+north", "any").
    pixel_m : pixel size (m). band_km, min_px_band : section length (km) and least size.
    n_boot : bootstrap resamples. min_scenes : least record length.
    max_delay_min : the largest delay of the bank (180, or 300 for very long estuaries).

    Returns
    -------
    dict with status ("ok", "no_intertidal" with fewer than 3,000 mask pixels, or
    "few_scenes"), the counts, the section delays, the per-pixel arrays (s_km, section,
    tau_px_min, z, sigma, a, b, z_marea0), level_range, record_dates, the hypsometric curve,
    cube_fingerprint and duration_s.
    """
    from . import provenance
    from .hypsometry import curve_with_uncertainty

    started = time.time()
    keep = extraction["keep"]
    if len(keep) < 3000:
        return {"status": "no_intertidal", "n_px": int(len(keep))}
    s_km = mouth_distance(extraction["sea"], extraction["inter"], keep, mouth_side, pixel_m)
    record = record_arrays(extraction, overpass_times, min_scenes)
    if record is None:
        return {"status": "few_scenes", "min_scenes": int(min_scenes)}
    taus = delay_taus(max_delay_min)
    bank = delay_bank(boundary, record["t_real"], taus)
    level_at_overpass = bank.at(0.0)
    delays = fit_section_delays(record["wet"], record["C"] > 0, bank, s_km, band_km, min_px_band,
                                n_boot, tau_bounds=(taus[0], taus[-1]), verbose=verbose)
    tau_px = pixel_delays(delays["centres_km"], delays["tau_used_min"], s_km, band_km)
    lo, hi = float(level_at_overpass.min()), float(level_at_overpass.max())
    z, sigma, a, b = invert_with_delays(record["Y"], record["C"], boundary, record["t_real"],
                                        tau_px, lo, hi, quality_min_bracket)
    hypsometry = curve_with_uncertainty(z, pixel_m=pixel_m, sigma_z=sigma)
    return {
        "status": "ok", "n_scenes": int(record["have"].sum()), "n_px": int(len(keep)),
        "n_px_z": int(np.isfinite(z).sum()),
        "record_dates": [str(day) for day in extraction["dates"][record["have"]]],
        "level_range": [lo, hi], **delays, "s_km": s_km, "tau_px_min": tau_px,
        "z": z, "sigma": sigma, "a": a, "b": b, "z_marea0": reading_at_ndwi_zero(z, sigma, a, b),
        "hypsometry": hypsometry, "cube_fingerprint": provenance.cube_fingerprint(cube),
        "duration_s": round(time.time() - started, 1),
    }


def save_json(path, data):
    """Write ``data`` as indented JSON, atomically (a temporary file, then a rename)."""
    temporary = str(path) + ".tmp"
    with open(temporary, "w", encoding="utf-8") as handle:
        json.dump(data, handle, indent=1, ensure_ascii=False)
    os.replace(temporary, path)
