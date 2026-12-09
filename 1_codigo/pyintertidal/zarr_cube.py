# -*- coding: utf-8 -*-
"""The yearly Zarr stores of an estuary, and the cube the MAREA method reads from them.

Every estuary keeps its Sentinel-2 images as one Zarr store per calendar year:

    <stores_root>/<site>/<year>.zarr

with small files beside the stores: ``<year>.job.json`` (the openEO job that made the year;
``<year>_<window>.job.json`` when a big box was split into sub-year jobs), ``<year>.verify.json``
(the comparison with the netCDF file(s) openEO sent) and ``overpass_times.json`` (the UTC time
of every scene).

Layout of a store (format ``pyintertidal-zarr-cube/1``, the same as every store written since
October 2026, so old and new stores open alike):

* Zarr version 2 with consolidated metadata (``.zmetadata``).
* Dimensions ``t, y, x``. ``t`` is the acquisition date as openEO labels it (00:00 UTC);
  ``y`` runs from north to south and ``x`` from west to east; both are pixel centres in metres
  in the UTM zone openEO chose for the box, 10 m apart.
* One variable per band, B03, B08 and SCL, holding the int16 values exactly as delivered
  (10000 x reflectance for B03 and B08, class codes for SCL); -32768 means no data.
* A ``crs`` variable with the coordinate system as WKT and the GDAL geotransform.
* Chunks of 16 dates x 256 x 256 pixels, compressed with Blosc/Zstd level 5 and byte shuffle.
* The global attribute ``complete = 1`` is written last, after the whole store was compared
  with the netCDF file: a store without it is not finished and is never read.

This module only reads stores; ``pyintertidal.download.to_zarr`` writes them.
"""
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

#: identifier of the store layout described above (global attribute ``format``)
FORMAT_ID = "pyintertidal-zarr-cube/1"
#: the bands MAREA reads: green and near infrared for the water index, and the scene classes
BANDS = ("B03", "B08", "SCL")
#: no-data value of the int16 bands, as openEO delivers it
FILL = -32768
#: native resolution of each band in metres (SCL is resampled from 20 m to 10 m by openEO)
NATIVE_RES_M = {"B03": 10, "B08": 10, "SCL": 20}
#: chunk shape of every band: 16 dates x 256 x 256 pixels of int16 = 2 MiB
CHUNKS = {"t": 16, "y": 256, "x": 256}
#: compression of every band: Blosc with Zstd level 5 and byte shuffle
COMPRESSOR = {"cname": "zstd", "clevel": 5, "shuffle": "shuffle"}


# ---------------------------------------------------------------------------
#  Where the stores are
# ---------------------------------------------------------------------------

def site_dir(site, stores_root):
    """The folder of one estuary, ``<stores_root>/<site>`` (a Path)."""
    return Path(stores_root) / str(site)


def store_path(site, year, stores_root):
    """The store of one year, ``<stores_root>/<site>/<year>.zarr`` (a Path)."""
    return site_dir(site, stores_root) / f"{int(year)}.zarr"


def sidecar_path(site, year, kind, stores_root):
    """A file kept beside a yearly store, ``<stores_root>/<site>/<year>.<kind>``.

    ``kind`` is ``"job.json"`` (the openEO job and its cost) or ``"verify.json"`` (the
    comparison of the store with the netCDF file it was made from).
    """
    return site_dir(site, stores_root) / f"{int(year)}.{kind}"


def overpass_path(site, stores_root):
    """``<stores_root>/<site>/overpass_times.json``: the UTC time of every scene, by date."""
    return site_dir(site, stores_root) / "overpass_times.json"


def year_window(year):
    """The openEO time window of one year, ``("YYYY-01-01", "YYYY+1-01-01")``.

    openEO excludes the last day of a temporal extent, so the window ends on the first day of
    the next year and still holds 31 December.
    """
    return f"{int(year):04d}-01-01", f"{int(year) + 1:04d}-01-01"


# ---------------------------------------------------------------------------
#  Which stores are finished
# ---------------------------------------------------------------------------

def store_attrs(path):
    """The global attributes of a store, read from its consolidated metadata ({} if none)."""
    metadata_file = Path(path) / ".zmetadata"
    if not metadata_file.is_file():
        return {}
    try:
        with open(metadata_file, encoding="utf-8") as handle:
            metadata = json.load(handle)
    except (OSError, ValueError):           # a store cut short while it was copied
        return {}
    return dict(metadata.get("metadata", {}).get(".zattrs", {}))


def is_complete(path):
    """True when the store at ``path`` is finished: our format and ``complete = 1``."""
    attrs = store_attrs(path)
    return attrs.get("complete") == 1 and attrs.get("format") == FORMAT_ID


def list_years(site, stores_root):
    """The years of ``site`` that have a finished store, sorted (a list of int)."""
    folder = site_dir(site, stores_root)
    if not folder.is_dir():
        return []
    years = []
    for entry in folder.iterdir():
        match = re.fullmatch(r"(\d{4})\.zarr", entry.name)     # <year>.zarr, nothing else
        if match and entry.is_dir() and is_complete(entry):
            years.append(int(match.group(1)))
    return sorted(years)


# ---------------------------------------------------------------------------
#  Reading
# ---------------------------------------------------------------------------

def open_store(path, bands=BANDS, masked=True):
    """One yearly store as a lazy xarray Dataset holding ``bands`` and ``crs``.

    ``masked=True`` gives float32 with NaN where there is no data, as xarray reads the netCDF
    files; ``masked=False`` gives the int16 values as stored (no data = -32768).
    """
    path = Path(path)
    if not (path / ".zmetadata").is_file():
        raise FileNotFoundError(f"{path}: not a consolidated Zarr store (no .zmetadata)")
    dataset = xr.open_zarr(path, consolidated=True, chunks={}, mask_and_scale=bool(masked),
                           decode_times=True)
    missing = [band for band in bands if band not in dataset.data_vars]
    if missing:
        raise KeyError(f"{path}: bands {missing} are not in the store")
    return dataset[list(bands) + ["crs"]]


def dates(dataset):
    """The acquisition dates of a store or cube as 'YYYY-MM-DD' strings."""
    return [str(day) for day in pd.DatetimeIndex(dataset["t"].values).strftime("%Y-%m-%d")]


def _same_grid(first, other):
    """True when two stores have the same pixel centres and the same coordinate system."""
    return (np.array_equal(first["x"].values, other["x"].values)
            and np.array_equal(first["y"].values, other["y"].values)
            and first["crs"].attrs.get("crs_wkt") == other["crs"].attrs.get("crs_wkt"))


def open_cube(site, stores_root, years=None, bands=BANDS, masked=True):
    """The finished yearly stores of ``site`` joined along time, lazily.

    ``years``: the years to open (default: every finished year). A year that is asked for but
    has no finished store raises FileNotFoundError. All the stores must share the grid; the
    dates must increase across them. Returns ``(dataset, paths)``: the joined Dataset and the
    list of store paths it was read from, oldest first. No sun or view angles are read.
    """
    finished = list_years(site, stores_root)
    wanted = finished if years is None else sorted(int(year) for year in years)
    absent = [year for year in wanted if year not in finished]
    if absent or not wanted:
        raise FileNotFoundError(f"{site}: no finished store for {absent or 'any year'} under "
                                f"{site_dir(site, stores_root)} (finished: {finished})")
    paths = [store_path(site, year, stores_root) for year in wanted]
    parts = [open_store(path, bands=bands, masked=masked) for path in paths]
    for year, part in zip(wanted[1:], parts[1:]):
        if not _same_grid(parts[0], part):          # another frame: the years cannot be joined
            raise ValueError(f"{site}: the {year} store is not on the grid of the {wanted[0]} store")
    if len(parts) == 1:
        dataset = parts[0]
    else:
        # join along time only; the grid and crs are the first store's (checked equal above)
        dataset = xr.concat(parts, dim="t", data_vars="minimal", coords="minimal",
                            compat="override", join="exact", combine_attrs="override")
    times = dataset["t"].values
    if len(times) > 1 and not np.all(np.diff(times) > np.timedelta64(0, "ns")):
        raise ValueError(f"{site}: the dates do not increase across the yearly stores")
    return dataset, paths


def time_block(pixels, chunk=None, budget_bytes=400_000_000, cap=128, bytes_per_obs=20):
    """How many dates one streamed block holds (the rule of pyintertidal.cube.auto_chunk).

    ``pixels`` is rows x columns. A block of dates must stay within ``budget_bytes`` (400 MB)
    at about 20 bytes per pixel and date (two float32 bands, the index, SCL and masks), with at
    least 4 and at most 128 dates. ``chunk`` forces the block size.
    """
    if chunk is not None:
        return max(1, int(chunk))
    return max(4, min(cap, int(budget_bytes / max(pixels * bytes_per_obs, 1))))


class ZarrCube:
    """The Sentinel-2 cube of one estuary, read from its yearly Zarr stores.

    It offers what the MAREA functions read from a cube (the interface of
    ``pyintertidal.cube.SentinelCube``): ``dates``, ``shape``, ``grid``, ``water``, ``bands``
    and ``stream``. The values are float32 with NaN where there is no data, as xarray gives
    them from the netCDF files, so every number computed downstream is the same.

    Attributes
    ----------
    site, stores_root : the estuary and the folder that holds ``<site>/<year>.zarr``.
    store_paths : the store paths that were opened, oldest year first.
    dates : 'YYYY-MM-DD' of every scene.
    shape : (rows, cols) of the grid.
    grid : (affine transform, CRS) as rasterio objects; the transform's origin is the
        upper-left pixel corner.
    crs_wkt : the coordinate system as WKT text.
    """

    water = "ndwi"                    # the water index of the method
    bands = BANDS                     # the bands it needs

    def __init__(self, site, stores_root, years=None):
        """Open the finished stores of ``site`` (all years, or ``years``) under ``stores_root``."""
        self.site = site
        self.stores_root = str(stores_root)
        self.dataset, self.store_paths = open_cube(site, stores_root, years=years)
        self.dates = dates(self.dataset)
        self.shape = (int(self.dataset.sizes["y"]), int(self.dataset.sizes["x"]))
        self.crs_wkt = self.dataset["crs"].attrs.get("crs_wkt")

    @property
    def grid(self):
        """``(transform, crs)``: the affine transform of the pixel corners and the rasterio CRS."""
        import rasterio.crs
        import rasterio.transform

        x_centres = np.asarray(self.dataset["x"].values, dtype="float64")
        y_centres = np.asarray(self.dataset["y"].values, dtype="float64")
        pixel_width = float(x_centres[1] - x_centres[0])     # +10 m
        pixel_step_y = float(y_centres[1] - y_centres[0])    # -10 m (north up)
        # the origin is the corner of the first pixel, half a pixel from its centre
        transform = rasterio.transform.from_origin(x_centres[0] - pixel_width / 2.0,
                                                   y_centres[0] - pixel_step_y / 2.0,
                                                   pixel_width, -pixel_step_y)
        return transform, rasterio.crs.CRS.from_wkt(self.crs_wkt)

    def stream(self, chunk=None):
        """Yield ``(time slice, {band: float32 array (dates, rows, cols)})`` block by block.

        The blocks have the size ``pyintertidal.cube.SentinelCube.stream`` uses for the same
        grid, so a function that reads blocks sees the same arrays from either cube.
        """
        dates_per_block = time_block(self.shape[0] * self.shape[1], chunk)
        for start in range(0, len(self.dates), dates_per_block):
            block = slice(start, min(start + dates_per_block, len(self.dates)))
            arrays = {band: np.asarray(self.dataset[band].isel(t=block).values)
                      for band in self.bands}
            yield block, arrays

    def __repr__(self):
        """A one-line description: site, number of scenes and grid size."""
        return (f"ZarrCube({self.site!r}: {len(self.dates)} scenes, "
                f"{self.shape[0]} x {self.shape[1]} px, {len(self.store_paths)} stores)")
