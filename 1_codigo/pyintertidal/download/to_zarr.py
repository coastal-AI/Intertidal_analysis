# -*- coding: utf-8 -*-
"""From the netCDF file(s) openEO sends for one year to the year's Zarr store.

Steps, for one year of one estuary:

1. ``read_netcdf`` opens each delivered netCDF part lazily, with the values untouched.
2. ``interpret_netcdf`` finds the three bands, the axes, the coordinate system and the no-data
   value of each band, and puts the bands in the store's order (dates increasing, north up).
3. ``write_store`` writes the store block by block (16 dates of one band at a time), reads
   every block back and compares it bit for bit with the netCDF block, then renames the folder
   ``<year>.zarr.tmp`` to ``<year>.zarr``. The store is not yet marked complete.
4. ``compare_with_netcdf`` compares the whole store with the netCDF parts again, band by band
   and date by date, and ``mark_complete`` sets ``complete = 1`` only if they are identical.

The values are never rescaled or converted: int16 in, int16 out, -32768 = no data.
"""
import datetime as dt
import json
import os
import re
import shutil
from pathlib import Path

import numpy as np

from .. import zarr_cube

#: resolution of the grid in metres
RESOLUTION_M = 10
#: a reflectance below this digital number (0.05 with the +1000 offset removed) counts as low
LOW_DN = 500
#: the band whose low values tell whether the +1000 L2A offset is in the data
RADIOMETRY_BAND = "B08"
#: the attributes that may hold a band's no-data value, in the order they are looked for
FILL_ATTRS = ("_FillValue", "missing_value", "nodata", "no_data", "nodata_value", "NoData",
              "no_data_value")
#: scale attributes a band may carry: kept as delivered_* so that no reader applies them
SCALE_ATTRS = ("scale_factor", "add_offset", "scale", "offset")
#: dimension names that mean time, rows and columns
AXIS_NAMES = {"t": {"t", "time", "times", "date", "dates", "datetime"},
              "y": {"y", "lat", "latitude", "northing", "row", "rows"},
              "x": {"x", "lon", "long", "longitude", "easting", "col", "cols", "column", "columns"}}
#: names of a variable that may hold the coordinate system
CRS_NAMES = {"crs", "spatial_ref", "grid_mapping", "transverse_mercator", "projection"}
#: what each band holds (the ``description`` attribute of the store's variables)
BAND_NOTES = {"SCL": "Sen2Cor scene classification (class codes), 20 m, nearest neighbour to 10 m"}
SPECTRAL_NOTE = ("L2A surface reflectance x 10000 (digital number as delivered by the backend; "
                 "not rescaled)")
#: the ``verification`` attribute of a store written but not yet compared with its netCDF
PENDING = ("pending: written whole, marked complete once its verification against the "
           "reference accepts it (verification_decision)")
#: the ``verification`` attribute of a finished store
VERIFIED = "identical to the netCDF file openEO sent"


class FormatError(ValueError):
    """The delivered netCDF file does not have the layout this module knows."""


def utc_now():
    """The current UTC time as ISO text, to the second (e.g. '2026-12-09T16:00:00+00:00')."""
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()


# ---------------------------------------------------------------------------
#  Reading and interpreting a delivered netCDF file
# ---------------------------------------------------------------------------

def read_netcdf(path):
    """Open a delivered netCDF file lazily, values untouched (no masking, no scaling)."""
    import xarray as xr

    return xr.open_dataset(path, mask_and_scale=False, decode_times=True, chunks={})


def band_key(name):
    """A comparable band name: 'B3', 'b03', 'SENTINEL2_L2A:B03' -> 'B03'; 'S2_SCL' -> 'SCL'."""
    text = re.split(r"[:/]", str(name).strip())[-1].upper()
    tail = re.split(r"[_.\-\s]+", text)[-1]                  # the part after a prefix
    for candidate in (text, tail):
        match = re.fullmatch(r"B0?(\d{1,2})(A?)", candidate)
        if match:
            number = int(match.group(1))
            return f"B{number}A" if match.group(2) else f"B{number:02d}"
    return tail if tail == "SCL" else text


def _python_value(value):
    """A numpy scalar as a plain Python value (for attributes and reports)."""
    if isinstance(value, (bytes, bytearray)):
        return value.decode("utf-8", "replace")
    try:
        return np.asarray(value).item()
    except (ValueError, TypeError):
        return str(value)


def _wkt_from(attrs):
    """The coordinate system in ``attrs`` as WKT text, or None."""
    for key in ("crs_wkt", "spatial_ref", "proj:wkt2", "wkt", "crs", "_CRS"):
        value = attrs.get(key)
        if isinstance(value, str) and any(word in value for word in
                                          ("PROJCS", "PROJCRS", "GEOGCS", "GEOGCRS")):
            return value
    return None


def interpret_netcdf(dataset, bands, source=""):
    """Find ``bands``, the axes, the CRS and the no-data values in one delivered netCDF file.

    Input: the Dataset from ``read_netcdf``. Output: a dict with
    ``bands`` {band: DataArray (t, y, x), no coordinates}, ``t`` (datetime64[ns]), ``y``
    (descending) and ``x`` (ascending) pixel centres in metres (float64), ``crs_wkt``,
    ``fills`` {band: no-data value} and ``delivered`` {band: variable name in the file}.
    Raises FormatError whenever the layout leaves a doubt, instead of guessing.
    """
    # 1. the axes: rename the time, row and column dimensions to t, y, x
    rename = {}
    for dim in dataset.dims:
        for axis, names in AXIS_NAMES.items():
            if str(dim).lower() in names and axis not in rename.values():
                rename[dim] = axis
    for axis in ("t", "y", "x"):
        if axis not in rename.values():
            raise FormatError(f"{source}: no {axis!r} dimension among {list(dataset.dims)}")
    dataset = dataset.rename({dim: axis for dim, axis in rename.items() if dim != axis})
    if not all(axis in dataset.coords for axis in ("t", "y", "x")):
        raise FormatError(f"{source}: the t, y and x dimensions need coordinate values")
    times = np.asarray(dataset["t"].values)
    if not np.issubdtype(times.dtype, np.datetime64):
        raise FormatError(f"{source}: the time coordinate was not decoded to dates")
    times = times.astype("datetime64[ns]")

    # 2. the bands: one variable per band, found by its name
    wanted = {band_key(band): band for band in bands}
    found, delivered = {}, {}
    for name in dataset.data_vars:
        dims = set(dataset[name].dims)
        if {"t", "y", "x"} <= dims and band_key(name) in wanted:
            band = wanted[band_key(name)]
            if band in found:
                raise FormatError(f"{source}: several variables look like band {band}")
            found[band], delivered[band] = dataset[name], str(name)
    missing = [band for band in bands if band not in found]
    if missing:
        raise FormatError(f"{source}: bands {missing} not found among {list(dataset.data_vars)}")

    # 3. the grid: regular 10 m axes, y descending and x ascending, dates sorted
    x_centres = np.asarray(dataset["x"].values, dtype="float64")
    y_centres = np.asarray(dataset["y"].values, dtype="float64")
    flips = {}
    if len(y_centres) > 1 and y_centres[1] > y_centres[0]:
        flips["y"] = slice(None, None, -1)                  # south up: flip to north up
        y_centres = y_centres[::-1]
    if len(x_centres) > 1 and x_centres[1] < x_centres[0]:
        flips["x"] = slice(None, None, -1)                  # east first: flip to west first
        x_centres = x_centres[::-1]
    for name, centres, sign in (("x", x_centres, 1.0), ("y", y_centres, -1.0)):
        steps = np.diff(centres)
        if len(centres) > 1 and not np.allclose(steps, sign * RESOLUTION_M, rtol=0,
                                                atol=1e-6 * RESOLUTION_M):
            raise FormatError(f"{source}: {name} spacing {np.unique(np.round(steps, 6))[:5]} is "
                              f"not the {RESOLUTION_M} m grid")
    if len(times) != len(np.unique(times)):
        raise FormatError(f"{source}: some dates appear twice")
    order = np.argsort(times, kind="stable")                # dates increasing
    for band in found:
        array = found[band].transpose("t", "y", "x")
        if flips:
            array = array.isel(flips)
        if not np.all(order == np.arange(len(times))):
            array = array.isel(t=order)
        found[band] = array.drop_vars(list(array.coords))   # positions only; axes kept below
    times = times[order]

    # 4. the coordinate system: the bands' grid-mapping variable, a crs variable or the globals
    crs_wkt = None
    holders = [str(found[band].attrs.get("grid_mapping")) for band in found
               if found[band].attrs.get("grid_mapping")]
    holders += [name for name in dataset.variables if str(name).lower() in CRS_NAMES]
    for name in holders:
        if name in dataset.variables and _wkt_from(dataset[name].attrs):
            crs_wkt = _wkt_from(dataset[name].attrs)
            break
    if crs_wkt is None:
        crs_wkt = _wkt_from(dataset.attrs)
    if crs_wkt is None:
        raise FormatError(f"{source}: no coordinate system in the file")

    # 5. the no-data value of each band: the declared one, else -32768 for integers
    fills = {}
    for band, array in found.items():
        declared = next((_python_value(array.attrs[key]) for key in FILL_ATTRS
                         if array.attrs.get(key) is not None), None)
        fill = declared if declared is not None else (
            zarr_cube.FILL if array.dtype.kind in "iu" else float("nan"))
        if array.dtype.kind in "iu" and not isinstance(fill, (int, np.integer)):
            if isinstance(fill, float) and float(fill).is_integer():
                fill = int(fill)                            # e.g. -32768.0 on an int16 band
            else:
                raise FormatError(f"{source}: band {band} is integer with no-data {fill!r}")
        fills[band] = fill
    return {"bands": found, "t": times, "y": y_centres, "x": x_centres, "crs_wkt": crs_wkt,
            "fills": fills, "delivered": delivered, "source": str(source)}


def combine_parts(parts):
    """Join the interpretations of several sub-year parts of one year along time.

    The parts must share the grid, the coordinate system, the dtypes and the no-data values,
    and no date may appear in two parts. Returns one interpretation like ``interpret_netcdf``.
    """
    import xarray as xr

    if len(parts) == 1:
        return parts[0]
    first = parts[0]
    for part in parts[1:]:
        same = (np.array_equal(part["x"], first["x"]) and np.array_equal(part["y"], first["y"])
                and part["crs_wkt"] == first["crs_wkt"] and part["fills"] == first["fills"]
                and all(part["bands"][b].dtype == first["bands"][b].dtype for b in first["bands"]))
        if not same:
            raise FormatError(f"{part['source']} is not on the grid of {first['source']}")
    times = np.concatenate([part["t"] for part in parts])
    if len(times) != len(np.unique(times)):
        raise FormatError("two parts of the year hold the same date")
    order = np.argsort(times, kind="stable")
    joined = {band: xr.concat([part["bands"][band] for part in parts], dim="t").isel(t=order)
              for band in first["bands"]}
    return dict(first, bands=joined, t=times[order],
                source=" + ".join(part["source"] for part in parts))


# ---------------------------------------------------------------------------
#  The store's dataset and its attributes
# ---------------------------------------------------------------------------

def epsg_from_wkt(wkt):
    """The EPSG code of a WKT text (an int), or None when it has none."""
    try:
        from pyproj import CRS

        return CRS.from_user_input(wkt).to_epsg()
    except Exception:                                       # pyproj could not read it
        codes = re.findall(r'AUTHORITY\["EPSG",\s*"(\d+)"\]', str(wkt))
        return int(codes[-1]) if codes else None


def canonical_dataset(found, bands):
    """The lazy Dataset of the store: one int16 variable per band, coordinates and ``crs``."""
    import xarray as xr

    data_vars = {}
    for band in bands:
        array = found["bands"][band]
        attrs = {"long_name": band, "units": "", "grid_mapping": "crs",
                 "native_resolution_m": zarr_cube.NATIVE_RES_M.get(band, RESOLUTION_M),
                 "resampling": ("none (native 10 m grid)" if zarr_cube.NATIVE_RES_M.get(band) == 10
                                else "nearest neighbour 20 m -> 10 m (resample_spatial method 'near')"),
                 "description": BAND_NOTES.get(band, SPECTRAL_NOTE),
                 "delivered_as": found["delivered"].get(band, ""),
                 "delivered_dtype": str(array.dtype)}
        for key in SCALE_ATTRS:                             # never applied, only recorded
            if key in array.attrs:
                attrs[f"delivered_{key}"] = _python_value(array.attrs[key])
        data = array.data
        native = np.dtype(array.dtype).newbyteorder("=")    # the machine's byte order
        if np.dtype(array.dtype) != native:
            data = data.astype(native)
        data_vars[band] = (("t", "y", "x"), data, attrs)
    dataset = xr.Dataset(data_vars=data_vars,
                         coords={"t": ("t", np.asarray(found["t"], dtype="datetime64[ns]")),
                                 "y": ("y", np.asarray(found["y"], dtype="float64")),
                                 "x": ("x", np.asarray(found["x"], dtype="float64"))})
    dataset["t"].attrs = {"standard_name": "time", "axis": "T",
                          "long_name": "acquisition date as labelled by openEO"}
    dataset["y"].attrs = {"standard_name": "projection_y_coordinate", "units": "m", "axis": "Y",
                          "long_name": "y coordinate of projection (pixel centre)"}
    dataset["x"].attrs = {"standard_name": "projection_x_coordinate", "units": "m", "axis": "X",
                          "long_name": "x coordinate of projection (pixel centre)"}
    x_centres, y_centres = found["x"], found["y"]
    step_x = float(x_centres[1] - x_centres[0]) if len(x_centres) > 1 else float(RESOLUTION_M)
    step_y = float(y_centres[1] - y_centres[0]) if len(y_centres) > 1 else -float(RESOLUTION_M)
    # GDAL geotransform: corner of the first pixel, pixel width, 0, corner y, 0, pixel height
    geotransform = (f"{x_centres[0] - step_x / 2:.6f} {step_x:.6f} 0 "
                    f"{y_centres[0] - step_y / 2:.6f} 0 {step_y:.6f}")
    epsg = epsg_from_wkt(found["crs_wkt"])
    dataset["crs"] = xr.DataArray(np.int32(0), attrs={
        "crs_wkt": found["crs_wkt"], "spatial_ref": found["crs_wkt"], "GeoTransform": geotransform,
        "epsg_code": f"EPSG:{epsg}" if epsg else "", "long_name": "coordinate reference system"})
    return dataset


def encoding(dataset, bands, fills):
    """The ``to_zarr`` encoding of the store: chunks, compressor, no-data and dtype per band;
    the dates as integer days since 1990-01-01 when all are at 00:00, else integer seconds."""
    import pandas as pd
    from numcodecs import Blosc

    shuffle = {"shuffle": Blosc.SHUFFLE, "bitshuffle": Blosc.BITSHUFFLE,
               "noshuffle": Blosc.NOSHUFFLE}[zarr_cube.COMPRESSOR["shuffle"]]
    compressor = Blosc(cname=zarr_cube.COMPRESSOR["cname"], clevel=zarr_cube.COMPRESSOR["clevel"],
                       shuffle=shuffle)
    result = {}
    for band in bands:
        array = dataset[band]
        chunks = chunk_shape(array.shape)
        entry = {"chunks": chunks, "compressor": compressor, "dtype": array.dtype}
        if fills.get(band) is not None:
            entry["_FillValue"] = np.asarray(fills[band], dtype=array.dtype)[()]
        result[band] = entry
    times = pd.DatetimeIndex(dataset["t"].values)
    if len(times) and bool((times == times.normalize()).all()):
        result["t"] = {"units": "days since 1990-01-01", "calendar": "proleptic_gregorian",
                       "dtype": "int32"}
    else:
        result["t"] = {"units": "seconds since 1970-01-01", "calendar": "proleptic_gregorian",
                       "dtype": "int64"}
    return result


def chunk_shape(shape):
    """The store's chunks (16, 256, 256) cut to an array of ``shape`` (dates, rows, cols)."""
    return tuple(int(max(1, min(zarr_cube.CHUNKS[dim], size)))
                 for dim, size in zip(("t", "y", "x"), shape))


def radiometry_counts(block, fill, low=LOW_DN):
    """Per date of a (dates, rows, cols) block: valid pixels, and valid pixels with 1 <= DN < low.

    0 is left out, as it is the L2A products' own no-data.
    """
    valid = (block != 0) & (block != fill)
    low_values = valid & (block >= 1) & (block < low)
    return valid.sum(axis=(1, 2)), low_values.sum(axis=(1, 2))


def radiometry_summary(per_date, pixels, band, low=LOW_DN):
    """Whether the +1000 L2A offset is in the values of a year, from per-date counts.

    With the offset, a digital number below ``low`` would be a reflectance below -0.05, which
    does not happen; without it, water gives such numbers. The 90th percentile of the per-date
    share over dates with data (>= 1 % of the grid) decides: below 0.2 % "+1000 in the values",
    above 1 % "no offset", between "unclear".
    """
    shares = [low_count / valid for valid, low_count in per_date.values()
              if valid >= max(1, 0.01 * pixels)]
    p90 = float(np.percentile(shares, 90)) if shares else None
    state = ("unknown (no date with data)" if p90 is None else "+1000 in the values" if p90 < 0.002
             else "no offset" if p90 > 0.01 else "unclear")
    return {"band": band, "low_dn": low, "dates_used": len(shares),
            "p90_share_below_low": None if p90 is None else round(p90, 5),
            "offset_state": state,
            "per_date_valid_low": {day: [int(v), int(lo)] for day, (v, lo) in per_date.items()}}


# ---------------------------------------------------------------------------
#  Writing, checking and finishing a store
# ---------------------------------------------------------------------------

def write_store(dataset, fills, out, attrs, log=print):
    """Write ``dataset`` to the store ``out`` block by block, reading every block back.

    The store is first written as ``<out>.tmp``: a template with the metadata, then one write
    per band and block of 16 dates, each read back and compared bit for bit with the delivered
    block. Then the radiometry attribute and ``verification = PENDING`` are added, the metadata
    consolidated, and the folder renamed to ``out``. A store already at ``out`` is moved aside
    to ``<out>.superseded-<UTC>``, never deleted. Returns the store's Path.
    """
    import dask.array as da
    import xarray as xr
    import zarr

    out = Path(out)
    tmp = out.with_name(out.name + ".tmp")
    if tmp.exists():                                         # a write cut short earlier
        shutil.rmtree(tmp)
    bands = [band for band in zarr_cube.BANDS if band in dataset.data_vars]
    n_dates, n_rows, n_cols = dataset.sizes["t"], dataset.sizes["y"], dataset.sizes["x"]
    chunks = chunk_shape((n_dates, n_rows, n_cols))
    template = xr.Dataset(
        {band: (("t", "y", "x"), da.empty((n_dates, n_rows, n_cols), dtype=dataset[band].dtype,
                                          chunks=chunks), dataset[band].attrs) for band in bands},
        coords={axis: dataset[axis] for axis in ("t", "y", "x")})
    template["crs"] = dataset["crs"]
    template.attrs = dict(attrs, complete=0, format=zarr_cube.FORMAT_ID)
    template.to_zarr(tmp, mode="w", compute=False, encoding=encoding(template, bands, fills),
                     zarr_format=2, consolidated=False)
    day_labels = zarr_cube.dates(dataset)
    per_date = {}                                            # radiometry counts of RADIOMETRY_BAND
    block_size = chunks[0]                                   # 16 dates: one chunk deep
    for start in range(0, n_dates, block_size):
        stop = min(n_dates, start + block_size)
        for band in bands:
            block = np.asarray(dataset[band].isel(t=slice(start, stop)).values)
            part = xr.Dataset({band: (("t", "y", "x"), da.from_array(block, chunks=chunks))})
            part.to_zarr(tmp, region={"t": slice(start, stop), "y": slice(0, n_rows),
                                      "x": slice(0, n_cols)}, mode="r+", consolidated=False)
            back = zarr.open_array(store=str(tmp / band), mode="r")[start:stop]
            if not np.array_equal(back, block):              # bit for bit
                raise RuntimeError(f"{band}, dates {day_labels[start]}..{day_labels[stop - 1]}: "
                                   f"the block read back from {tmp} differs from the delivered one")
            if band == RADIOMETRY_BAND:
                valid, low = radiometry_counts(block, fills.get(band))
                for offset in range(len(valid)):
                    per_date[day_labels[start + offset]] = (int(valid[offset]), int(low[offset]))
        log(f"dates {day_labels[start]}..{day_labels[stop - 1]} written and read back identical")
    group = zarr.open_group(str(tmp), mode="r+")
    if RADIOMETRY_BAND in bands:
        group.attrs["radiometry"] = json.dumps(
            radiometry_summary(per_date, n_rows * n_cols, RADIOMETRY_BAND))
    group.attrs["verification"] = PENDING
    zarr.consolidate_metadata(str(tmp))
    check = zarr_cube.open_store(tmp, bands=bands, masked=False)   # reopens as written?
    if check.sizes["t"] != n_dates or zarr_cube.dates(check) != day_labels:
        raise RuntimeError(f"{tmp}: the written store does not reopen as written")
    check.close()
    if out.exists():
        stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S")
        aside = out.with_name(f"{out.name}.superseded-{stamp}")
        os.replace(out, aside)
        log(f"a store was already at {out}: moved aside to {aside.name} (kept)")
    os.replace(tmp, out)
    return out


def compare_with_netcdf(store, found, bands=zarr_cube.BANDS, block_size=16):
    """Compare a written store with the interpreted netCDF part(s) it was made from.

    Checks the dates, the pixel centres, the coordinate system, the no-data values and every
    value of every band, block by block. Returns a dict whose ``verdict`` is ``"identical"`` or
    ``"differs"``, with what differs.
    """
    stored = zarr_cube.open_store(store, bands=bands, masked=False)
    problems = []
    if not np.array_equal(stored["t"].values.astype("datetime64[ns]"), found["t"]):
        problems.append("dates")
    if not (np.array_equal(stored["x"].values, found["x"])
            and np.array_equal(stored["y"].values, found["y"])):
        problems.append("pixel centres")
    if stored["crs"].attrs.get("crs_wkt") != found["crs_wkt"]:
        problems.append("coordinate system")
    differing = {}
    for band in bands:
        stored_fill = stored[band].encoding.get("_FillValue", stored[band].attrs.get("_FillValue"))
        if _python_value(stored_fill) != found["fills"][band]:
            problems.append(f"{band} no-data value")
        if "dates" in problems or "pixel centres" in problems:
            continue                                         # values cannot be paired
        count = 0
        for start in range(0, len(found["t"]), block_size):
            window = slice(start, start + block_size)
            mine = np.asarray(stored[band].isel(t=window).values)
            theirs = np.asarray(found["bands"][band].isel(t=window).values)
            count += int(np.count_nonzero(mine != theirs))
        if count:
            differing[band] = count
            problems.append(f"{band} values")
    stored.close()
    return {"verdict": "differs" if problems else "identical", "problems": problems,
            "differing_pixel_dates": differing, "store": str(store), "netcdf": found["source"],
            "bands": list(bands), "dates": len(found["t"]),
            "shape": [len(found["y"]), len(found["x"])], "checked_utc": utc_now()}


def mark_complete(store):
    """Mark a verified store as finished (``complete = 1``) and consolidate its metadata again."""
    import zarr

    group = zarr.open_group(str(store), mode="r+")
    group.attrs["verification"] = VERIFIED
    group.attrs["complete"] = 1
    zarr.consolidate_metadata(str(store))
    return Path(store)


def convert_year(netcdf_paths, store, about, verify_path, log=print):
    """Turn the netCDF part(s) of one year into the finished store ``store``.

    ``netcdf_paths``: the delivered parts of the year (one, or several sub-year windows).
    ``about``: provenance attributes of the store (site, year, box, job ids...).
    ``verify_path``: where the comparison report is written (JSON). Returns the verdict; the
    store is marked complete only when it is ``"identical"``.
    """
    parts = [interpret_netcdf(read_netcdf(path), zarr_cube.BANDS, source=path)
             for path in netcdf_paths]
    found = combine_parts(parts)
    dataset = canonical_dataset(found, zarr_cube.BANDS)
    write_store(dataset, found["fills"], store, about, log=log)
    report = compare_with_netcdf(store, found)
    with open(verify_path, "w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=1)
    if report["verdict"] == "identical":
        mark_complete(store)
        log(f"{Path(store).name}: identical to {len(netcdf_paths)} netCDF part(s); complete")
    else:
        log(f"{Path(store).name}: DIFFERS from its netCDF ({report['problems']}); not complete")
    return report["verdict"]
