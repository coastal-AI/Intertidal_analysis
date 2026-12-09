"""Shared test set-up: import pyintertidal from 1_codigo, and synthetic netCDF parts like openEO's."""
import sys
from pathlib import Path

import numpy as np
import pytest

CODE_DIR = Path(__file__).resolve().parents[1]          # the 1_codigo folder
if str(CODE_DIR) not in sys.path:
    sys.path.insert(0, str(CODE_DIR))


def write_part(path, dates, rows=40, cols=30, seed=0, y_ascending=False):
    """A small netCDF file with the layout openEO delivers: int16 B03, B08, SCL (no data -32768),
    pixel-centre coordinates 10 m apart in UTM zone 29N, and a ``crs`` variable with the WKT."""
    import xarray as xr
    from pyproj import CRS

    rng = np.random.default_rng(seed)
    x_centres = 500005.0 + 10.0 * np.arange(cols)               # west to east
    y_centres = 4740005.0 - 10.0 * np.arange(rows)              # north to south
    shape = (len(dates), rows, cols)
    green = rng.integers(200, 3000, shape).astype("int16")      # reflectance x 10000
    infrared = rng.integers(100, 4000, shape).astype("int16")
    classes = rng.choice(np.array([4, 5, 6, 3, 8, 9, 10], dtype="int16"), size=shape,
                         p=[0.4, 0.2, 0.25, 0.05, 0.04, 0.03, 0.03])
    green[0, :3, :3] = -32768                                   # some no data
    infrared[0, :3, :3] = -32768
    classes[0, :3, :3] = -32768
    if y_ascending:                                             # a south-up delivery
        y_centres = y_centres[::-1]
        green, infrared, classes = green[:, ::-1], infrared[:, ::-1], classes[:, ::-1]
    wkt = CRS.from_epsg(32629).to_wkt("WKT1_GDAL")
    band_attrs = {"long_name": "", "units": "", "grid_mapping": "crs"}
    dataset = xr.Dataset(
        {name: (("t", "y", "x"), values, dict(band_attrs, long_name=name))
         for name, values in (("B03", green), ("B08", infrared), ("SCL", classes))},
        coords={"t": np.array(dates, dtype="datetime64[ns]"), "x": x_centres, "y": y_centres})
    dataset["crs"] = xr.DataArray(np.bytes_(b""), attrs={"crs_wkt": wkt, "spatial_ref": wkt})
    encoding = {name: {"_FillValue": np.int16(-32768), "zlib": True} for name in ("B03", "B08", "SCL")}
    encoding["t"] = {"units": "days since 1990-01-01", "dtype": "int32"}
    dataset.to_netcdf(path, encoding=encoding)
    return path


def year_dates(year, count, step=5):
    """``count`` dates of ``year``, ``step`` days apart, as 'YYYY-MM-DD'."""
    start = np.datetime64(f"{year}-01-03")
    return [str(start + np.timedelta64(step * k, "D")) for k in range(count)]


@pytest.fixture()
def two_years(tmp_path):
    """Two yearly netCDF parts (2023: 20 dates, 2024: 18 dates) of one site, and their folder."""
    folder = tmp_path / "netcdf"
    folder.mkdir()
    parts = {2023: write_part(folder / "2023.nc", year_dates(2023, 20), seed=1),
             2024: write_part(folder / "2024.nc", year_dates(2024, 18), seed=2)}
    return parts


@pytest.fixture()
def stores(tmp_path, two_years):
    """The two parts converted to finished stores under ``tmp_path/stores/demo``."""
    from pyintertidal import zarr_cube
    from pyintertidal.download import to_zarr

    root = tmp_path / "stores"
    for year, path in two_years.items():
        (root / "demo").mkdir(parents=True, exist_ok=True)
        verdict = to_zarr.convert_year([str(path)], zarr_cube.store_path("demo", year, root),
                                       {"site": "demo", "year": year},
                                       zarr_cube.sidecar_path("demo", year, "verify.json", root),
                                       log=lambda message: None)
        assert verdict == "identical"
    return root
