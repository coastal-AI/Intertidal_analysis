"""stability.py: the scene screening (the reference map and the cloud share of each scene).

1. The reference map: every pixel is voted wet or dry over the clean scenes (bad SCL
   share of the whole frame at most ``clean_scene_max_bad``) and labelled 1 stable water
   (wet in at least ``stable_threshold`` of its votes), 2 stable land, or 0 transition,
   the transition zone being widened by ``transition_buffer_px`` pixels.
2. The cloud share of each scene: the bad share of the whole frame for a clean scene,
   and the bad share inside the transition zone for any other scene. A scene whose
   clouds miss the transition zone stays usable (``filter_dates``).
"""

from __future__ import annotations

import numpy as np

from . import water as W


def reference_and_clouds(cube, threshold=0.0, bad_classes=W.BAD_CLASSES, clear_classes=W.CLEAR_CLASSES,
                         clean_scene_max_bad=0.05, stable_threshold=0.95, transition_buffer_px=10,
                         chunk=None):
    """The reference map and the cloud share (%) of every scene, in two passes over the cube.

    Parameters
    ----------
    cube : a ZarrCube (``shape``, ``dates``, ``water``, ``stream``).
    threshold : the NDWI above which a clear look is wet.
    bad_classes, clear_classes : SCL classes counted as bad and as clear.
    clean_scene_max_bad : a scene votes in the reference map when its bad share of the
        whole frame is at most this fraction.
    stable_threshold : the share of votes that makes a pixel stable water or land.
    transition_buffer_px : the widening (binary dilation iterations) of the transition zone.

    Returns
    -------
    (reference, cloud_pct): reference uint8 (rows, cols) with 0 transition, 1 water,
    2 land; cloud_pct {date: bad share in %, rounded to 4 decimals}.
    """
    from scipy.ndimage import binary_dilation

    rows, cols = cube.shape
    dates = cube.dates

    # pass 1: wet and dry votes over the clean scenes, and each scene's bad share
    wet_votes = np.zeros((rows, cols), np.int64)
    dry_votes = np.zeros((rows, cols), np.int64)
    frame_bad = np.zeros(len(dates), np.float64)
    for block, bands in cube.stream(chunk):
        scl = np.nan_to_num(bands["SCL"], nan=0.0).astype(np.int16)
        bad = np.isin(scl, list(bad_classes))
        bad_share = bad.reshape(bad.shape[0], -1).mean(axis=1)
        frame_bad[block] = bad_share
        clean = bad_share <= clean_scene_max_bad
        if clean.any():
            wet, dry, _ = W.water_land_masks(cube.water, bands, threshold, clear_classes)
            wet_votes += wet[clean].sum(0)
            dry_votes += dry[clean].sum(0)

    votes = wet_votes + dry_votes
    votes[votes == 0] = 1                       # a pixel without votes is neither stable class
    stable_wet = (wet_votes / votes) >= stable_threshold
    stable_dry = (dry_votes / votes) >= stable_threshold
    transition = ~(stable_wet | stable_dry)
    if transition_buffer_px > 0:
        transition = binary_dilation(transition, iterations=int(transition_buffer_px))
    reference = np.zeros((rows, cols), np.uint8)
    reference[stable_wet] = 1
    reference[stable_dry] = 2
    reference[transition] = 0

    # pass 2: the bad share inside the transition zone for the scenes that are not clean
    in_transition = reference == 0
    n_transition = max(int(in_transition.sum()), 1)
    cloud_pct = {}
    for block, bands in cube.stream(chunk):
        block_bad = frame_bad[block]
        scl = None
        if np.any(block_bad > clean_scene_max_bad):
            scl = np.nan_to_num(bands["SCL"], nan=0.0).astype(np.int16)
        for offset, share in enumerate(block_bad):
            day = dates[block.start + offset]
            if share <= clean_scene_max_bad:
                cloud_pct[day] = round(float(share) * 100, 4)
            else:
                bad = np.isin(scl[offset], list(bad_classes))
                cloud_pct[day] = round(float(bad[in_transition].sum()) / n_transition * 100, 4)
    return reference, cloud_pct


def filter_dates(cloud_pct, cloud_threshold=0.10):
    """The dates whose cloud share is at most ``cloud_threshold`` (a fraction), sorted."""
    return sorted(day for day, pct in cloud_pct.items() if pct / 100.0 <= cloud_threshold)
