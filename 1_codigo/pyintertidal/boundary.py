"""boundary.py: the water level at the estuary mouth.

A boundary is any object with ``levels(times)`` returning the level (m) at the given
instants. The production uses EOT20 at the centre of the box (``PyTMDBoundary``) and,
where a tide gauge has a cached record, the mean of EOT20 and the gauge
(``EnsembleBoundary`` of the model and ``InterpolatedGauges`` of one ``GaugeBoundary``).
Nothing here downloads data: gauge records are read from a local cache
(``pyintertidal.gauges.load_cached_ioc``).
"""

from __future__ import annotations

import sys

import numpy as np

#: The fixed reference instant of every phase in this package.
EPOCH = np.datetime64("1992-01-01T00:00:00")

#: Constituent periods (h), Doodson's principal set; used by ``gauges.despike``.
PERIODS_H = {
    "M2": 12.4206012, "S2": 12.0000000, "N2": 12.6583475, "K2": 11.9672348,
    "K1": 23.9344697, "O1": 25.8193417, "P1": 24.0658902, "Q1": 26.8683567,
    "M4": 6.2103006, "M6": 4.1402004, "MS4": 6.1033393, "MN4": 6.2691739,
}


def model_tides(**kwargs):
    """``eo_tides.model.model_tides`` with ``sys.stdout`` and ``sys.stderr`` restored.

    eo-tides wraps the standard streams (colorama) on every call; after many calls the
    next print fails with RecursionError, so the streams are put back after each call.
    The prediction itself is untouched.
    """
    from eo_tides.model import model_tides as eo_model_tides

    stdout, stderr = sys.stdout, sys.stderr
    try:
        return eo_model_tides(**kwargs)
    finally:
        sys.stdout, sys.stderr = stdout, stderr


def hours_since_epoch(times):
    """Hours (float) from ``EPOCH`` to each of ``times`` (naive UTC)."""
    import pandas as pd

    index = pd.DatetimeIndex(pd.to_datetime(times))
    if index.tz is not None:
        index = index.tz_localize(None)
    return (index.values - EPOCH) / np.timedelta64(1, "h")


def box_centre(west, south, east, north):
    """The centre (lat, lon) of a box in degrees: the point where the tide model is read.

    It is the centroid of the box polygon as shapely computes it, which is what the
    production used; it can differ from (south + north) / 2 in the last bits, and the
    tide model is read exactly there.
    """
    from shapely.geometry import box

    centre = box(west, south, east, north).centroid
    return centre.y, centre.x


def _naive_utc(times):
    """``times`` as a pandas DatetimeIndex without time zone (UTC)."""
    import pandas as pd

    index = pd.DatetimeIndex(pd.to_datetime(times))
    return index.tz_localize(None) if index.tz is not None else index


class PyTMDBoundary:
    """A global ocean tide model (EOT20 in the production) at one point, through eo-tides.

    Parameters
    ----------
    model : the model name as pyTMD knows it ("EOT20").
    lat, lon : the prediction point (degrees).
    directory : the folder that holds the model folder (for EOT20: the folder with EOT20/).

    The prediction extrapolates from the nearest ocean cell (extrapolate=True, no
    distance cut-off), because the centre of an estuary box often falls on land in the
    model grid.
    """

    def __init__(self, model, lat, lon, directory="tide_models"):
        self.name = model
        self.model = model
        self.lat = float(lat)
        self.lon = float(lon)
        self.directory = directory

    def levels(self, times):
        """The tide (m) at ``times``, in time order of the input (which must be sorted)."""
        index = _naive_utc(times)
        frame = model_tides(x=[self.lon], y=[self.lat], time=index, model=self.model,
                            directory=self.directory, crs="EPSG:4326", extrapolate=True,
                            cutoff=np.inf, parallel=False)
        return frame.reset_index().sort_values("time")["tide_height"].to_numpy(float)

    def __repr__(self):
        return f"<PyTMDBoundary {self.name!r}>"


class GaugeBoundary:
    """A measured level record (a tide gauge), read by linear interpolation.

    Parameters
    ----------
    times, levels : the samples (instants and m).
    max_gap : an instant farther than this from both neighbouring samples reads NaN, so
        a hole in the record is never bridged by a straight line.
    """

    def __init__(self, times, levels, name="gauge", max_gap="1h"):
        import pandas as pd

        index = _naive_utc(times)
        order = np.argsort(index.values)
        self.times = index[order]
        self.values = np.asarray(levels, dtype=float)[order]
        self.name = name
        self.max_gap_s = float(pd.Timedelta(max_gap).total_seconds())

    def levels(self, times):
        """The level (m) at ``times``; NaN outside the record or across a gap."""
        index = _naive_utc(times)
        sample_s = self.times.view("int64").astype(float) / 1e9       # seconds since 1970
        query_s = index.view("int64").astype(float) / 1e9
        out = np.interp(query_s, sample_s, self.values, left=np.nan, right=np.nan)
        after = np.searchsorted(sample_s, query_s)
        before = np.clip(after - 1, 0, len(sample_s) - 1)
        after = np.clip(after, 0, len(sample_s) - 1)
        gap = np.minimum(np.abs(query_s - sample_s[before]), np.abs(sample_s[after] - query_s))
        out[gap > self.max_gap_s] = np.nan
        return out

    def __repr__(self):
        return f"<GaugeBoundary {self.name!r}>"


class EnsembleBoundary:
    """The mean of several boundaries (NaN members drop out at that instant)."""

    def __init__(self, providers, name="ensemble"):
        self.providers = list(providers)
        self.name = name

    def levels(self, times):
        """The nan-mean (m) of the members' levels at ``times``."""
        stack = np.vstack([provider.levels(times) for provider in self.providers])
        return np.nanmean(stack, axis=0)

    def __repr__(self):
        return f"<EnsembleBoundary {self.name!r}>"


class InterpolatedGauges:
    """Gauges blended by inverse squared distance (with one gauge: its own level).

    Members without data at an instant drop out of the average there.
    """

    def __init__(self, gauges, distances_km, name="gauges"):
        self.gauges = list(gauges)
        distance = np.maximum(np.asarray(distances_km, float), 1.0)
        self.weights = (1.0 / distance ** 2) / np.sum(1.0 / distance ** 2)
        self.name = name

    def levels(self, times):
        """The weighted mean level (m) of the gauges that read at each instant."""
        stack = np.vstack([gauge.levels(times) for gauge in self.gauges])
        weight = self.weights[:, None] * np.isfinite(stack)
        numerator = np.nansum(np.nan_to_num(stack) * weight, axis=0)
        denominator = weight.sum(axis=0)
        return np.where(denominator > 0, numerator / np.maximum(denominator, 1e-12), np.nan)

    def __repr__(self):
        return f"<InterpolatedGauges {self.name!r}>"


def nearest_gauges(lat, lon, n, stations_path, max_km=400.0):
    """The ``n`` IOC stations closest to (lat, lon), within ``max_km``.

    ``stations_path`` is the IOC station list (ioc_stations.json of the gauge cache).
    Returns [(code, name, km)] sorted by great-circle distance (Earth radius 6371 km).
    """
    import json

    with open(stations_path, encoding="utf-8") as handle:
        stations = json.load(handle)
    rows = stations if isinstance(stations, list) else stations.get("stations", stations)
    out = []
    for station in rows:
        try:
            station_lat, station_lon = float(station["Lat"]), float(station["Lon"])
        except (KeyError, TypeError, ValueError):
            continue
        dlat = np.radians(station_lat - lat)
        dlon = np.radians(station_lon - lon)
        haversine = (np.sin(dlat / 2) ** 2
                     + np.cos(np.radians(lat)) * np.cos(np.radians(station_lat)) * np.sin(dlon / 2) ** 2)
        km = 2 * 6371.0 * np.arcsin(np.sqrt(haversine))
        if km <= max_km:
            out.append((station["Code"], station.get("Location", station["Code"]), float(km)))
    out.sort(key=lambda row: row[2])
    return out[:int(n)]
