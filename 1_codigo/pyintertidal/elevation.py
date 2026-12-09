"""elevation.py: the per-pixel NDWI curve fit behind every MAREA elevation.

A pixel's NDWI against the water level h follows a step smoothed by the relief inside
the pixel: NDWI(h) = a + b * Phi((h - mu) / sigma), Phi the standard normal distribution
function, mu the elevation (the curve's midpoint) and sigma the width of the step.
"""

from __future__ import annotations

import numpy as np
from scipy.special import erf


def _fit_block(Y, C, tide, mu_grid, sg_grid):
    """Least-squares fit of the NDWI curve for a block of pixels.

    For each candidate (mu, sigma) of the grids, the offset a and amplitude b have a
    closed-form least-squares solution, so the fit is a sweep over a 2-D grid instead of
    an iterative optimiser; each pixel keeps the (a, b, mu, sigma) of least squared error.

    Parameters
    ----------
    Y : (scenes, pixels) NDWI.
    C : (scenes, pixels) weight of each look: 0/1 (clear or not) or a float weight.
    tide : (scenes,) level at each look (m).
    mu_grid, sg_grid : candidate elevations and widths (m).

    Returns
    -------
    (a, b, mu, sigma, rmse, n_obs), each of length pixels; n_obs is the sum of the weights.
    """
    weight = C.astype(np.float64)
    # weighted NDWI, 0 where the look does not count
    weighted_y = np.where(weight > 0, Y, 0.0).astype(np.float64) * weight

    n_obs = weight.sum(axis=0)
    sum_y = weighted_y.sum(axis=0)
    sum_yy = (np.where(weight > 0, Y, 0.0) * weighted_y).sum(axis=0)

    best_loss = np.full(Y.shape[1], np.inf)
    best = np.zeros((4, Y.shape[1]))

    for mu in mu_grid:
        for sg in sg_grid:
            phi = 0.5 * (1.0 + erf((tide - mu) / (sg * np.sqrt(2.0))))    # (scenes,)
            sum_p = weight.T @ phi
            sum_pp = weight.T @ (phi * phi)
            sum_yp = weighted_y.T @ phi
            det = n_obs * sum_pp - sum_p * sum_p
            ok = det > 1e-9                                                # a solvable 2 x 2 system
            b = np.where(ok, (n_obs * sum_yp - sum_p * sum_y) / np.where(ok, det, 1.0), 0.0)
            a = np.where(n_obs > 0, (sum_y - b * sum_p) / np.where(n_obs > 0, n_obs, 1.0), 0.0)
            # the squared error of the fit, from the sums alone
            loss = (sum_yy - 2 * a * sum_y - 2 * b * sum_yp + a * a * n_obs
                    + 2 * a * b * sum_p + b * b * sum_pp)
            better = ok & (loss < best_loss)
            best_loss = np.where(better, loss, best_loss)
            best[0] = np.where(better, a, best[0])
            best[1] = np.where(better, b, best[1])
            best[2] = np.where(better, mu, best[2])
            best[3] = np.where(better, sg, best[3])

    rmse = np.sqrt(np.maximum(best_loss, 0.0) / np.maximum(n_obs, 1.0))
    return best[0], best[1], best[2], best[3], rmse, n_obs
