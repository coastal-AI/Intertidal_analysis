"""water.py: the water index and the cloud classes of the scene screening.

The screening (``pyintertidal.stability``) calls a look wet when its NDWI,
(B03 - B08) / (B03 + B08), is above a threshold (0 in the production), and counts a look
as clear or bad from the Sentinel-2 Scene Classification (SCL). The MAREA inversion uses
its own clear classes (``pyintertidal.marea.CLEAR``).
"""

from __future__ import annotations

import numpy as np

#: SCL classes treated as cloud or bad: cloud shadow, cloud medium and high probability, thin cirrus.
BAD_CLASSES = (3, 8, 9, 10)
#: SCL classes accepted as a clear look by the screening: vegetation, bare soil, water and
#: 12 (a project class for flooded marsh that SCL itself never writes).
CLEAR_CLASSES = (4, 5, 6, 12)


def index_block(water, blocks):
    """The NDWI of a block ``{band: (dates, rows, cols) array}`` as float32.

    NDWI = (B03 - B08) / (B03 + B08), NaN where B03 + B08 = 0 or a band is NaN.
    ``water`` must be "ndwi" (the only index of the method).
    """
    if water != "ndwi":
        raise ValueError(f"unknown water index {water!r}; the method uses 'ndwi'")
    green = np.asarray(blocks["B03"], np.float32)
    nir = np.asarray(blocks["B08"], np.float32)
    with np.errstate(invalid="ignore", divide="ignore"):
        total = green + nir
        return np.where(total != 0, (green - nir) / total, np.nan).astype(np.float32)


def water_land_masks(water, blocks, threshold, clear_classes=CLEAR_CLASSES):
    """Boolean ``(wet, dry, clear)`` masks of one block of dates.

    ``clear`` comes from SCL (NaN counts as class 0); ``wet`` and ``dry`` are the clear
    looks with a finite NDWI above, or at or below, ``threshold``.
    """
    scl = np.nan_to_num(np.asarray(blocks["SCL"]), nan=0.0).astype(np.int16)
    clear = np.isin(scl, list(clear_classes))
    index = index_block(water, blocks)
    finite = np.isfinite(index)
    wet = clear & finite & (index > threshold)
    dry = clear & finite & (index <= threshold)
    return wet, dry, clear


def otsu_threshold(index_samples, clip=(-0.4, 0.25)):
    """Otsu's split of a pooled sample of NDWI values, clipped to ``clip``.

    Returns 0.0 with fewer than 100 finite values. A value at either end of ``clip``
    means the sample was not bimodal and should not be trusted.
    """
    from skimage.filters import threshold_otsu

    values = np.asarray(index_samples)
    values = values[np.isfinite(values)]
    if values.size < 100:
        return 0.0
    return float(np.clip(float(threshold_otsu(values)), clip[0], clip[1]))


def calibrate_threshold(cube, n_scenes=12, max_pixels=400_000, chunk=None, clip=(-0.4, 0.25), verbose=True):
    """The Otsu water threshold of the cube's clearest scenes (a check; the method uses 0).

    1. Every scene is ranked by its share of bad SCL classes, on every 8th row and column.
    2. The clear-look NDWI values of the ``n_scenes`` clearest scenes are pooled, thinned
       to about ``max_pixels`` values in all.
    3. The threshold is Otsu's split of that sample (``otsu_threshold``).

    ``cube`` is a ZarrCube (``dates``, ``stream``). Returns ``(threshold, info)``, info
    holding the number of values, the scenes used and whether the value was clipped.
    """
    subsample = 8
    cloudiness = []
    for block, bands in cube.stream(chunk):
        for offset in range(block.stop - block.start):
            tile = np.nan_to_num(np.asarray(bands["SCL"][offset][::subsample, ::subsample]),
                                 nan=0.0).astype(np.int16)
            cloudiness.append((float(np.isin(tile, list(BAD_CLASSES)).mean()), block.start + offset))
    cloudiness.sort()
    clearest = sorted(index for _, index in cloudiness[:int(n_scenes)])

    samples, used = [], []
    per_scene = max_pixels // max(len(clearest), 1)
    for block, bands in cube.stream(chunk):
        for offset in range(block.stop - block.start):
            scene = block.start + offset
            if scene not in clearest:
                continue
            one = {band: np.asarray(values[offset])[None] for band, values in bands.items()}
            index = index_block(cube.water, one)[0]
            scl = np.nan_to_num(one["SCL"][0], nan=0.0).astype(np.int16)
            values = index[np.isin(scl, list(CLEAR_CLASSES)) & np.isfinite(index)]
            if values.size:
                samples.append(values[:: max(1, values.size // per_scene)])
                used.append(cube.dates[scene])
    if not samples:
        return 0.0, {"note": "no clear-sky samples found"}
    pooled = np.concatenate(samples)
    threshold = otsu_threshold(pooled, clip=clip)
    info = {"threshold": threshold, "n_pixels": int(pooled.size), "n_scenes": len(used),
            "scenes": used, "clipped": threshold in clip}
    if verbose:
        print(f"[water] Otsu on {pooled.size:,} clear pixels from {len(used)} scenes -> {threshold:+.3f}"
              + ("  (clipped: the sample was not clearly bimodal)" if info["clipped"] else ""))
    return threshold, info
