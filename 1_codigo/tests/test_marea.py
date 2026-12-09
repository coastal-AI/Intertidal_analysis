"""The MAREA steps of pyintertidal.marea: extraction, inversion, quality rule and MAREA-0."""
import inspect
import math

import numpy as np
from scipy.special import ndtri

from pyintertidal import marea


class FakeCube:
    """A tiny in-memory cube with the ZarrCube interface (dates, shape, grid, stream, crs_wkt)."""

    def __init__(self, green, nir, scl):
        from pyproj import CRS
        from rasterio.transform import from_origin

        self.bands_data = {"B03": green, "B08": nir, "SCL": scl}
        self.dates = [f"2024-01-{day + 1:02d}" for day in range(green.shape[0])]
        self.shape = green.shape[1:]
        self.crs_wkt = CRS.from_epsg(32630).to_wkt()
        self.grid = (from_origin(400000.0, 4800000.0, 10.0, 10.0), None)

    def stream(self, chunk=None):
        step = chunk or 3
        for start in range(0, len(self.dates), step):
            block = slice(start, min(start + step, len(self.dates)))
            yield block, {band: values[block].astype(np.float32) for band, values in self.bands_data.items()}


def test_extract_follows_the_documented_rules():
    rng = np.random.default_rng(1)
    shape = (40, 6, 7)
    green = rng.uniform(0, 2000, shape)
    nir = rng.uniform(0, 2000, shape)
    scl = rng.choice([4, 5, 6, 7, 8, 3], size=shape, p=[0.3, 0.2, 0.2, 0.15, 0.1, 0.05]).astype(float)
    green[0, 0, 0] = np.nan                                 # a missing value
    ex = marea.extract(FakeCube(green, nir, scl))
    clear = np.isin(scl, marea.CLEAR)
    g, n = green.astype(np.float32), nir.astype(np.float32)
    with np.errstate(invalid="ignore", divide="ignore"):
        wet = clear & ((g - n) / np.maximum(g + n, 1) > 0)
        ndwi = np.where(g + n != 0, (g - n) / (g + n), np.nan)
    share = np.where(clear.sum(0) > 30, wet.sum(0) / np.maximum(clear.sum(0), 1), np.nan)
    inter = np.isfinite(share) & (share > 0.1) & (share < 0.9)
    assert np.array_equal(ex["inter"], inter)
    assert np.array_equal(ex["keep"], np.where(inter.ravel())[0])
    rows, cols = ex["keep"] // 7, ex["keep"] % 7
    assert np.array_equal(ex["Y"], ndwi[:, rows, cols].astype(np.float32), equal_nan=True)
    assert np.array_equal(ex["C"], clear[:, rows, cols])
    assert ex["Y"].dtype == np.float32 and list(ex["dates"]) == FakeCube(green, nir, scl).dates


def test_quality_rule_drops_unbracketed_elevations():
    rng = np.random.default_rng(0)
    h = rng.uniform(-1, 1, 120)
    z_true = np.array([0.0, 0.97])                          # 0.97: only about 2 scenes with the level above it
    Y = np.where(h[:, None] > z_true[None, :], 0.4, -0.3) + rng.normal(0, 0.05, (120, 2))
    C = np.ones((120, 2))
    z0, _ = marea.invert_series(Y, C, h, -1, 1)
    z3, _ = marea.invert_series(Y, C, h, -1, 1, min_bracket=3)
    assert np.isfinite(z0).all()
    assert np.isfinite(z3[0]) and np.isnan(z3[1])
    assert abs(z3[0] - z0[0]) < 1e-12                       # kept pixels are untouched


def test_quality_rule_counts_only_clear_observations():
    h = np.linspace(-1, 1, 40)
    Y = np.where(h[:, None] > 0.0, 0.4, -0.3)
    C = np.ones((40, 1))
    C[h < -0.2] = 0                                         # every observation below -0.2 m is cloudy
    z, _ = marea.invert_series(Y, C, h, -1, 1, min_bracket=3)
    assert np.isfinite(z[0])
    C[h < 0.0] = 0                                          # now none below the elevation
    z, _ = marea.invert_series(Y, C, h, -1, 1, min_bracket=3)
    assert np.isnan(z[0])


def test_defaults_are_the_production_ones():
    assert inspect.signature(marea.invert_series).parameters["min_bracket"].default == 0
    assert marea.QUALITY_MIN_BRACKET == 3
    assert inspect.signature(marea.reconstruct).parameters["quality_min_bracket"].default == 3
    assert marea.CLEAR == (4, 5, 6, 7)
    assert marea.delay_taus(180) == marea.BANK_TAUS and marea.TAU_BOUNDS == (-45.0, 180.0)
    assert marea.delay_taus(300)[-1] == 300.0 and len(marea.delay_taus(300)) == 24


def test_amplitudes_do_not_change_z_and_sigma():
    rng = np.random.default_rng(3)
    h = rng.uniform(-2, 2, 90)
    z_true = rng.uniform(-1, 1, 50)
    Y = 0.1 + 0.5 * (h[:, None] > z_true[None, :]) + rng.normal(0, 0.05, (90, 50))
    C = (rng.random((90, 50)) > 0.2).astype(float)
    z, sigma = marea.invert_series(Y, C, h, min_bracket=3)
    z2, sigma2, a, b = marea.invert_series(Y, C, h, min_bracket=3, return_amplitudes=True)
    assert np.array_equal(z, z2, equal_nan=True) and np.array_equal(sigma, sigma2, equal_nan=True)
    assert np.isfinite(a).all() and np.isfinite(b).all()


def test_marea0_is_the_crossing_of_ndwi_zero():
    z = np.array([0.0, 0.5, 0.2, np.nan, 0.1])
    sigma = np.array([0.2, 0.1, 0.3, 0.2, 0.2])
    a = np.array([-0.3, 0.2, -0.6, -0.3, -0.1])           # pixel 2: a + b < 0, no crossing; pixel 3: no V0
    b = np.array([0.8, 0.5, 0.5, 0.8, 0.1])               # pixel 4: -a/b = 1, no crossing
    h0 = marea.reading_at_ndwi_zero(z, sigma, a, b)
    expected = z[0] + sigma[0] * ndtri(0.3 / 0.8)
    assert h0[0] == expected
    assert np.isnan(h0[1]) and np.isnan(h0[2]) and np.isnan(h0[3]) and np.isnan(h0[4])
    # the fitted curve is 0 there
    assert abs(a[0] + b[0] * 0.5 * (1 + math.erf((h0[0] - z[0]) / (sigma[0] * math.sqrt(2))))) < 1e-12


def test_pixel_delays_round_and_zero_without_distance():
    s_km = np.array([0.0, 1.0, 4.0, 7.0, np.nan])
    tau = marea.pixel_delays(np.array([1.2, 4.0, 7.0]), np.array([0.0, 10.0, 30.0]), s_km, band_km=3.0)
    assert tau[-1] == 0.0                                    # no water path: delay 0
    assert np.all(tau == np.round(tau)) and np.all(np.diff(tau[:4]) >= 0)
    assert np.array_equal(marea.pixel_delays(np.array([0.0]), np.array([0.0]), s_km), np.zeros(5))


def test_section_delays_clip_negative_and_write_positive_zero():
    from pyintertidal import tide_estimators as te

    rng = np.random.default_rng(0)
    wet = rng.random((50, 100)) > 0.5
    bank = te.ShiftBank([-15.0, 0.0, 15.0], [rng.normal(0, 1, 50)] * 3)
    out = marea.fit_section_delays(wet, np.ones_like(wet), bank, np.full(100, np.nan), n_boot=0)
    assert out["tau_used_min"].tolist() == [0.0] and not np.signbit(out["tau_used_min"][0])
    assert np.all(out["section"] == 0)


def test_record_arrays_refuses_short_records():
    ex = {"dates": np.array(["2024-01-01", "2024-01-02"]), "Y": np.zeros((2, 3), np.float32),
          "C": np.ones((2, 3), bool)}
    assert marea.record_arrays(ex, {"2024-01-01": "2024-01-01T11:00:00"}, min_scenes=2) is None
    rec = marea.record_arrays(ex, {"2024-01-01": "2024-01-01T11:00:00", "2024-01-02": "2024-01-02T11:00:00"}, 2)
    assert rec["have"].all() and rec["Y"].dtype == np.float64 and not rec["wet"].any()


def test_nan_ndwi_on_a_clear_look_becomes_zero():
    ex = {"dates": np.array(["2024-01-01"]), "Y": np.array([[np.nan, 0.3]], np.float32),
          "C": np.array([[True, True]])}
    rec = marea.record_arrays(ex, {"2024-01-01": "2024-01-01T11:00:00"}, 1)
    assert rec["Y"][0, 0] == 0.0 and not rec["wet"][0, 0] and rec["wet"][0, 1]


def test_reconstruct_refuses_small_masks():
    ex = {"keep": np.arange(10)}
    assert marea.reconstruct(None, None, ex, {})["status"] == "no_intertidal"
