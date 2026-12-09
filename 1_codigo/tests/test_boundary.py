"""The boundary providers of pyintertidal.boundary and the gauge cache of pyintertidal.gauges."""
import json

import numpy as np
import pandas as pd
from shapely.geometry import box

from pyintertidal import boundary, gauges


def test_gauge_reads_nan_across_gaps():
    times = pd.to_datetime(["2024-01-01 00:00", "2024-01-01 00:10", "2024-01-01 05:00"])
    member = boundary.GaugeBoundary(times, [0.0, 1.0, 2.0])
    out = member.levels(pd.to_datetime(["2024-01-01 00:05", "2024-01-01 02:30", "2024-01-02 00:00"]))
    assert out[0] == 0.5 and np.isnan(out[1]) and np.isnan(out[2])


def test_one_interpolated_gauge_is_the_gauge_bit_for_bit():
    rng = np.random.default_rng(0)
    times = pd.date_range("2024-01-01", periods=500, freq="5min")
    member = boundary.GaugeBoundary(times, rng.normal(0, 1, 500))
    query = pd.date_range("2024-01-01 00:02", periods=300, freq="7min")
    blend = boundary.InterpolatedGauges([member], [12.3])
    assert np.array_equal(blend.levels(query), member.levels(query), equal_nan=True)


def test_ensemble_is_the_nan_mean():
    class Fixed:
        def __init__(self, values):
            self.values = np.asarray(values, float)

        def levels(self, times):
            return self.values

    ensemble = boundary.EnsembleBoundary([Fixed([1.0, 2.0]), Fixed([3.0, np.nan])])
    assert np.array_equal(ensemble.levels(None), [2.0, 2.0])


def test_box_centre_is_the_shapely_centroid():
    for west, south, east, north in [(-4.44, 43.34, -4.36, 43.405), (-8.3, 43.4, -8.1, 43.6)]:
        centre = box(west, south, east, north).centroid
        assert boundary.box_centre(west, south, east, north) == (centre.y, centre.x)


def test_cached_gauge_keeps_the_majority_sensor(tmp_path):
    rows = [{"stime": f"2024-01-01 00:{m:02d}:00", "slevel": m / 10, "sensor": "rad"} for m in range(0, 30, 5)]
    rows += [{"stime": "2024-01-01 00:00:00", "slevel": 9.0, "sensor": "prs"}]
    (tmp_path / "ioc_test_2024-01-01_2024-01-02.json").write_text(json.dumps(rows))
    frame = gauges.load_cached_ioc("test", tmp_path)
    assert len(frame) == 6 and frame["level_m"].max() < 9
    assert gauges.load_cached_ioc("none", tmp_path) is None   # nothing cached: None, never a download
