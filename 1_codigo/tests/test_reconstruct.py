"""marea.reconstruct on a small synthetic estuary equals its steps run one by one."""
import numpy as np
import pandas as pd

from pyintertidal import marea


class Tide:
    """A boundary: an M2-like tide (m) at any instant."""

    name = "synthetic"

    def levels(self, times):
        hours = (pd.DatetimeIndex(times) - pd.Timestamp("2024-01-01")) / pd.Timedelta("1h")
        return 1.5 * np.sin(2 * np.pi * np.asarray(hours, float) / 12.42)


class Cube:
    """Sea on the top rows, a sloping flat below; B03/B08 make NDWI > 0 where the level is above the flat."""

    def __init__(self, n_dates=80, rows=70, cols=60):
        from pyproj import CRS
        from rasterio.transform import from_origin

        rng = np.random.default_rng(2)
        self.times = pd.date_range("2024-01-01 11:00", periods=n_dates, freq="1D") + pd.to_timedelta(
            rng.integers(0, 600, n_dates), unit="min")
        self.dates = [str(t.date()) for t in self.times]
        self.shape = (rows, cols)
        self.crs_wkt = CRS.from_epsg(32630).to_wkt()
        self.grid = (from_origin(400000.0, 4800000.0, 10.0, 10.0), None)
        self.store_paths, self.stores_root = [], None
        level = Tide().levels(self.times)
        bed = np.linspace(2.0, -1.2, rows)[:, None] + 0.1 * rng.normal(size=(rows, cols))
        bed[:8] = -5.0                                           # permanent sea
        wet = level[:, None, None] > bed[None]
        self.green = np.where(wet, 900.0, 600.0) + rng.normal(0, 20, wet.shape)
        self.nir = np.where(wet, 300.0, 1500.0) + rng.normal(0, 20, wet.shape)
        self.scl = np.where(rng.random(wet.shape) < 0.05, 9.0, 5.0)

    def stream(self, chunk=None):
        for start in range(0, len(self.dates), chunk or 10):
            block = slice(start, min(start + (chunk or 10), len(self.dates)))
            yield block, {"B03": self.green[block], "B08": self.nir[block], "SCL": self.scl[block]}


def test_reconstruct_is_the_steps():
    cube, tide = Cube(), Tide()
    ex = marea.extract(cube)
    assert len(ex["keep"]) >= 3000
    overpass = dict(zip(cube.dates, cube.times))
    result = marea.reconstruct(cube, tide, ex, overpass, mouth_side="north", min_scenes=40, n_boot=0, verbose=False)
    assert result["status"] == "ok" and result["n_scenes"] == 80
    record = marea.record_arrays(ex, overpass, 40)
    s_km = marea.mouth_distance(ex["sea"], ex["inter"], ex["keep"], "north", 10.0)
    tau_px = marea.pixel_delays(result["centres_km"], result["tau_used_min"], s_km)
    level = np.asarray(tide.levels(record["t_real"]), float)
    z, sigma, a, b = marea.invert_with_delays(record["Y"], record["C"], tide, record["t_real"], tau_px,
                                              level.min(), level.max())
    assert np.array_equal(result["z"], z, equal_nan=True) and np.array_equal(result["sigma"], sigma, equal_nan=True)
    assert np.array_equal(result["z_marea0"], marea.reading_at_ndwi_zero(z, sigma, a, b), equal_nan=True)
    assert np.isfinite(result["z"]).mean() > 0.5
    assert result["cube_fingerprint"]["stores"] == {}
