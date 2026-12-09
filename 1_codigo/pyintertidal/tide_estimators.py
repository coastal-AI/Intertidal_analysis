"""tide_estimators.py: the delay of the tide inside the estuary.

The level at a point inside the estuary is taken as the level at the mouth read
some minutes earlier, h(s, t) = h_mouth(t - tau(s)), the delay tau growing with the
distance s from the mouth. tau is fitted per section of the estuary from the wet/dry
record of its pixels by a Bernoulli likelihood: a pixel of elevation z is wet with
probability Phi((h - z) / sigma), Phi the standard normal distribution function. The
elevation z and the width sigma of each pixel are profiled out (the best value per
pixel on a grid), so only the section delays go to the optimiser.

Only the delay is fitted, never a gain on the level: the affine theorem of the project
shows that binary wet/dry data cannot measure the gain or the datum of the level, only
its timing.
"""

from __future__ import annotations

import numpy as np
from scipy.special import erf


def _phi(x):
    """The standard normal distribution function Phi(x)."""
    return 0.5 * (1.0 + erf(x / np.sqrt(2.0)))


class ShiftBank:
    """The boundary level h_mouth(t - tau) for any delay tau between the bank's shifts.

    Parameters
    ----------
    shifts_min : the delays of the bank (min).
    series : one level series (m) per delay, each with one value per scene.

    ``at(tau)`` interpolates linearly between the two nearest shifts, so the likelihood
    is a smooth function of the delay for the optimiser.
    """

    def __init__(self, shifts_min, series):
        order = np.argsort(shifts_min)
        self.taus = np.asarray(shifts_min, float)[order]
        self.H = np.asarray(series, float)[order]      # (shifts, scenes)

    def at(self, tau_min):
        """The level series (m, one per scene) at delay ``tau_min`` (clipped to the bank)."""
        tau = float(np.clip(tau_min, self.taus[0], self.taus[-1]))
        lower = int(np.searchsorted(self.taus, tau) - 1)
        lower = max(0, min(lower, len(self.taus) - 2))
        weight = (tau - self.taus[lower]) / (self.taus[lower + 1] - self.taus[lower])
        return (1 - weight) * self.H[lower] + weight * self.H[lower + 1]


def _band_nll(wet, clear, h, z_grid, sigma0, sg_grid=None, min_looks=6):
    """The mean Bernoulli negative log-likelihood of one section.

    Each pixel's elevation z (on ``z_grid``) and width sigma (in ``sg_grid``, or the
    fixed ``sigma0`` when ``sg_grid`` is None) take their best value for that pixel; the
    likelihood of a look is Phi((h - z) / sigma) when wet and 1 - Phi(...) when dry,
    clipped to [1e-4, 1 - 1e-4].

    Parameters
    ----------
    wet, clear : bool (scenes, pixels).
    h : (scenes,) level (m). z_grid : (levels,) candidate elevations (m).
    min_looks : pixels with fewer clear looks are left out.

    Returns
    -------
    (mean negative log-likelihood per clear look, number of pixels used).
    """
    wet_looks = (wet & clear).astype(np.float32)
    dry_looks = (~wet & clear).astype(np.float32)
    best = None
    for width in ([sigma0] if sg_grid is None else sg_grid):
        p_wet = np.clip(_phi((h[:, None] - z_grid[None, :]) / width), 1e-4, 1 - 1e-4)   # (scenes, levels)
        # log-likelihood of every pixel at every candidate z, as two matrix products
        log_lik = wet_looks.T @ np.log(p_wet) + dry_looks.T @ np.log1p(-p_wet)   # (pixels, levels)
        pixel_best = log_lik.max(axis=1)
        best = pixel_best if best is None else np.maximum(best, pixel_best)
    n_clear = clear.sum(axis=0)
    used = n_clear >= min_looks
    return -float(best[used].sum() / max(n_clear[used].sum(), 1)), int(used.sum())


def make_bands_fixed(s_km, length_km=3.0, min_px=500):
    """Sections of fixed length along the mouth distance.

    Section k spans [k L, (k + 1) L) km, L = ``length_km``. A section with fewer than
    ``min_px`` pixels is merged with the next one (a thin last section with the previous
    one), so every section has enough pixels to fix its own delay; the estuary's length
    sets how many there are.

    Parameters
    ----------
    s_km : (pixels,) distance from the mouth (km), NaN without a water path.

    Returns
    -------
    (edges_km, centres_km, section): the raw section edges, the median distance of each
    merged section's pixels, and the section of every pixel (-1 without a distance).
    """
    s = np.asarray(s_km, float)
    finite = np.isfinite(s)
    n_raw = int(np.floor(np.nanmax(s) / length_km)) + 1
    raw = np.where(finite, np.floor(s / length_km).astype(int), -1)
    raw = np.clip(raw, -1, n_raw - 1)
    counts = np.bincount(raw[raw >= 0], minlength=n_raw)
    # forward merge of thin sections: label[k] is the merged section of raw section k
    label = np.arange(n_raw)
    k = 0
    while k < n_raw:
        j = k
        while counts[label == label[k]].sum() < min_px and j + 1 < n_raw:
            j += 1
            label[label == label[j]] = label[k]
        k = j + 1
    # a thin last section joins the previous one
    labels = np.unique(label)
    if len(labels) > 1 and counts[label == labels[-1]].sum() < min_px:
        label[label == labels[-1]] = labels[-2]
    labels = np.unique(label)
    renumber = {old: new for new, old in enumerate(labels)}
    section = np.full(len(s), -1, int)
    section[raw >= 0] = [renumber[label[r]] for r in raw[raw >= 0]]
    edges = np.array([k * length_km for k in range(n_raw + 1)])
    centres = np.array([float(np.median(s[section == b])) for b in range(len(labels))])
    return edges, centres, section


def smooth_lag_profile(centers_km, tau_min, s_query_km, bandwidth_km=3.0):
    """The delay as a smooth function of the mouth distance.

    Gaussian-kernel smoothing (width ``bandwidth_km``) of the section delays, with an
    anchor of delay 0 at distance 0, then made non-decreasing along s and non-negative.

    Returns the delay (min) at every ``s_query_km``; NaN where s is NaN.
    """
    centres = np.concatenate([[0.0], np.asarray(centers_km, float)])
    delays = np.concatenate([[0.0], np.asarray(tau_min, float)])
    s = np.asarray(s_query_km, float)
    out = np.full(s.shape, np.nan)
    finite = np.isfinite(s)
    weights = np.exp(-0.5 * ((s[finite][:, None] - centres[None, :]) / bandwidth_km) ** 2)
    out[finite] = (weights * delays[None, :]).sum(axis=1) / weights.sum(axis=1)
    # monotone along s: the running maximum in order of distance
    order = np.argsort(s[finite])
    values = out[finite][order]
    out_finite = out[finite]
    out_finite[order] = np.maximum.accumulate(values)
    out[finite] = np.maximum(out_finite, 0.0)
    return out


def bootstrap_lags(wet, clear, bank, band_of, centers_km, n_bands, n_boot=30, seed=7, **kwargs):
    """Scene bootstrap of the section delays.

    ``m2a_rasch`` is refitted on ``n_boot`` resamples of the scenes (with replacement;
    draw b uses its own generator, seed + 100 + b, for the pixel subsample). The
    2.5 and 97.5 percentiles of each column are the 95 % interval of that section's delay.
    The draws run in threads (the likelihood's matrix products release the GIL); the
    result does not depend on the number of threads.

    Returns an (n_boot, n_bands) array of delays (min).
    """
    rng = np.random.default_rng(seed)
    n_scenes = wet.shape[0]
    draws = [rng.integers(0, n_scenes, n_scenes) for _ in range(n_boot)]

    def one(b):
        scenes = draws[b]
        resampled_bank = ShiftBank(bank.taus, bank.H[:, scenes])
        fit = m2a_rasch(wet[scenes], clear[scenes], resampled_bank, band_of, centers_km, n_bands,
                        rng=np.random.default_rng(seed + 100 + b), **kwargs)
        return fit["tau"]

    try:
        import os

        from joblib import Parallel, delayed
        n_jobs = max(1, min(n_boot, (os.cpu_count() or 2) - 2))
        taus = Parallel(n_jobs=n_jobs, prefer="threads")(delayed(one)(b) for b in range(n_boot))
    except ImportError:
        taus = [one(b) for b in range(n_boot)]
    return np.asarray(taus, float)


def m2a_rasch(wet, clear, bank, band_of, centers_km, n_bands, sigma0=0.20,
              tau_bounds=(-30.0, 120.0), z_points=60, rng=None, max_px_band=1200,
              sg_grid=None, min_looks=6):
    """The section delays by profiled Bernoulli likelihood, monotone inland.

    The mouth section is pinned at delay 0. The free parameters are the increments of
    the delay from one section to the next, each between 0 and ``tau_bounds[1]`` / 60 h,
    so the delay can only grow inland. They are fitted in hours (every parameter of order
    1) by L-BFGS-B (at most 60 iterations, finite-difference step 1e-3). Each section uses
    at most ``max_px_band`` pixels (a random subsample drawn with ``rng``); a section with
    fewer than 50 pixels does not enter the likelihood. The elevation grid has
    ``z_points`` levels from 0.3 m below to 0.3 m above the record's level range at delay 0.

    Parameters
    ----------
    wet, clear : bool (scenes, pixels).
    bank : ShiftBank of the boundary level.
    band_of : (pixels,) section of each pixel. centers_km : section centres (km).
    sg_grid : the widths sigma profiled per pixel (m).

    Returns
    -------
    dict with tau (min, per section, the mouth included), nll (the achieved mean negative
    log-likelihood), centers_km and converged.
    """
    from scipy.optimize import minimize

    rng = rng or np.random.default_rng(1)
    cols_by_band = []
    for k in range(n_bands):
        cols = np.where(band_of == k)[0]
        if len(cols) > max_px_band:
            cols = np.sort(rng.choice(cols, max_px_band, replace=False))
        cols_by_band.append(cols)

    level_at_zero = bank.at(0.0)
    z_grid = np.linspace(level_at_zero.min() - 0.3, level_at_zero.max() + 0.3, z_points)
    n_free = n_bands - 1

    def unpack(theta):
        # the parameters are increments (h): their running sum is the delay of each section
        lags = np.cumsum(theta)
        return np.concatenate([[0.0], lags * 60.0])

    def objective(theta):
        tau = unpack(theta)
        total, n_used = 0.0, 0
        for k in range(n_bands):
            cols = cols_by_band[k]
            if len(cols) < 50:
                continue
            nll, n_px = _band_nll(wet[:, cols], clear[:, cols], bank.at(tau[k]),
                                  z_grid, sigma0, sg_grid=sg_grid, min_looks=min_looks)
            total += nll * n_px
            n_used += n_px
        return total / max(n_used, 1)

    bounds = [(0.0, tau_bounds[1] / 60.0)] * n_free
    result = minimize(objective, np.zeros(n_free), method="L-BFGS-B", bounds=bounds,
                      options={"maxiter": 60, "eps": 1e-3})
    return {"tau": unpack(result.x), "nll": float(result.fun),
            "centers_km": centers_km, "converged": bool(result.success)}
