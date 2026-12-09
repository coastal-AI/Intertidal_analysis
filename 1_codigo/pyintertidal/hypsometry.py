"""hypsometry.py: the hypsometric curve of a MAREA map (area below each elevation)."""

from __future__ import annotations

import numpy as np


def curve_with_uncertainty(z_keep, pixel_m=10.0, sigma_z=None, n_bins=80, n_draws=30, seed=20260820):
    """The area below each elevation, with a band from the per-pixel uncertainty.

    The curve is the mapped area (km2) below each of ``n_bins`` levels between the 0.5
    and 99.5 percentiles of the elevations. With ``sigma_z``, it is recomputed
    ``n_draws`` times with every elevation jittered by its own sigma (normal draws from
    ``numpy.random.default_rng(seed)``; a missing sigma takes the median sigma), and the
    5-95 % envelope is returned. Pixels without elevation are left out.

    Parameters
    ----------
    z_keep : (pixels,) elevations (m), NaN where none.
    pixel_m : pixel size (m). sigma_z : (pixels,) widths sigma (m) or None.

    Returns
    -------
    dict with z (the levels, m), area_km2 (area below each level), area_lo and area_hi
    (the envelope), integral (the hypsometric integral, 0-1) and area_total_km2.
    Raises ValueError with fewer than 100 elevations.
    """
    z = np.asarray(z_keep, float)
    ok = np.isfinite(z)
    elevations = z[ok]
    if elevations.size < 100:
        raise ValueError("too few pixels with an elevation (fewer than 100)")
    pixel_km2 = (float(pixel_m) ** 2) / 1e6
    levels = np.linspace(float(np.percentile(elevations, 0.5)),
                         float(np.percentile(elevations, 99.5)), int(n_bins))

    def area_below(values):
        # the number of values below each level, times the pixel area
        return np.searchsorted(np.sort(values), levels) * pixel_km2

    area = area_below(elevations)
    if sigma_z is not None:
        sigma = np.asarray(sigma_z, float)[ok]
        sigma = np.where(np.isfinite(sigma), sigma, np.nanmedian(sigma))
        rng = np.random.default_rng(seed)
        draws = np.stack([area_below(elevations + sigma * rng.standard_normal(elevations.size))
                          for _ in range(int(n_draws))])
        low = np.percentile(draws, 5, axis=0)
        high = np.percentile(draws, 95, axis=0)
    else:
        low = high = area
    fraction = area / area[-1] if area[-1] else area
    span = levels[-1] - levels[0]
    integral = float(np.trapezoid(1.0 - fraction, (levels - levels[0]) / span)) if span > 0 else float("nan")
    return {"z": levels, "area_km2": area, "area_lo": low, "area_hi": high,
            "integral": integral, "area_total_km2": float(elevations.size * pixel_km2)}
