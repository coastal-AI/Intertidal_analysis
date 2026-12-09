"""gauges.py: tide-gauge records read from the local cache of IOC sea-level data.

The cache holds the raw IOC JSON chunks ``ioc_<code>_<start>_<end>.json``. Nothing here
downloads: a station without cached chunks gives None, and the caller decides (notebook
02 stops with a clear error when the gauge it was given has no record).
IOC sea-level data are distributed under CC BY-NC.
"""

from __future__ import annotations

import os

import numpy as np


def despike(df, window="61min", max_dev_m=0.75, max_abs_m=6.0, harmonic_cap_m=2.5):
    """Remove what an IOC record carries that is not sea level.

    Two rules:

    - spikes (e.g. -10 m sentinels): a sample is dropped when it is more than
      ``max_dev_m`` from the rolling median of its ``window`` (time based, centred) or
      more than ``max_abs_m`` from the record's median;
    - plateaus of a stuck sensor: with more than 5,000 good samples, a sample is dropped
      when it is more than ``harmonic_cap_m`` from the record's own harmonic fit (the
      constituents of ``boundary.PERIODS_H``, least squares on at most about 200,000
      samples), fitted twice, the second time without the first pass's outliers.

    Parameters
    ----------
    df : frame with columns time and level_m (m).

    Returns
    -------
    A frame (time, level_m) without the dropped samples, sorted, without duplicate times.
    """
    import pandas as pd

    from .boundary import PERIODS_H, hours_since_epoch

    series = pd.Series(df["level_m"].to_numpy(float), index=pd.DatetimeIndex(df["time"]))
    series = series[~series.index.duplicated()].sort_index()
    anomaly = series - series.median()
    rolling_median = anomaly.rolling(window, center=True).median()
    ok = ((anomaly - rolling_median).abs() <= max_dev_m) & (anomaly.abs() <= max_abs_m)
    ok = ok.to_numpy()
    if harmonic_cap_m is not None and ok.sum() > 5000:
        hours = hours_since_epoch(series.index)
        values = anomaly.to_numpy()
        # design matrix: a constant and a cosine and sine per constituent
        columns = [np.ones_like(hours)]
        for name in PERIODS_H:
            omega = 2 * np.pi / PERIODS_H[name]
            columns += [np.cos(omega * hours), np.sin(omega * hours)]
        design = np.column_stack(columns)
        for _ in range(2):
            fit_rows = ok.copy()
            step = max(1, int(fit_rows.sum() // 200000))          # about 200,000 rows suffice
            rows = np.flatnonzero(fit_rows)[::step]
            coefficients = np.linalg.lstsq(design[rows], values[rows], rcond=None)[0]
            residual = values - design @ coefficients
            ok = ok & (np.abs(residual) <= harmonic_cap_m)
    return pd.DataFrame({"time": series.index[ok], "level_m": series.to_numpy()[ok]})


def cached_chunks(code, cache_dir):
    """The cached IOC chunk files of station ``code`` in ``cache_dir``, sorted by name."""
    import glob

    return sorted(glob.glob(os.path.join(cache_dir, f"ioc_{code}_*.json")))


def load_cached_ioc(code, cache_dir):
    """One cached IOC record as a frame (time, level_m), or None when nothing is cached.

    Every chunk of the station is read and joined; when the station reports several
    sensors, the one with most samples is kept. Times are sorted and duplicates (the
    chunks overlap) dropped. ``level_m`` is in m above the gauge's own zero.
    """
    import json

    import pandas as pd

    raw = []
    for path in cached_chunks(code, cache_dir):
        with open(path, encoding="utf-8") as handle:
            raw += json.load(handle)
    if not raw:
        return None
    frame = pd.DataFrame(raw)
    if "sensor" in frame:
        frame = frame[frame["sensor"] == frame["sensor"].value_counts().idxmax()]
    return (pd.DataFrame({"time": pd.to_datetime(frame["stime"]),
                          "level_m": pd.to_numeric(frame["slevel"], errors="coerce")})
            .dropna().sort_values("time").drop_duplicates("time"))
