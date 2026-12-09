"""The NMMA datum rule of pyintertidal.datum."""
import numpy as np
import pandas as pd

from pyintertidal import datum


def test_constants():
    assert datum.Z0 == {"bil3": -2.063, "fer2": -1.880, "san2": -2.558}
    assert (datum.MSL2011_NMMA, datum.FER2_MSL2011) == (0.288, 2.161)
    assert (datum.HALF_MIN, datum.STEP_MIN) == (745, 5)


def test_zero_of_scenes_and_villaviciosa():
    zero = datum.zero_of_scenes([0.2, 0.2, np.nan], [True, False, True], -1.88, 2.9)
    assert np.allclose(zero[:2], [-1.88 + 0.1 + 1.45, -1.88 + 0.2]) and np.isnan(zero[2])
    assert np.isclose(datum.villaviciosa_zero(2.2), 0.288 + 0.039)


def test_mean_25h_needs_80_percent():
    t = pd.DatetimeIndex(["2024-01-02 11:00"])
    offsets = pd.to_timedelta(np.arange(-745, 746, 5), unit="min")
    grid = pd.DatetimeIndex(t[0] + offsets)
    G, E = np.full(len(grid), 3.0), np.full(len(grid), 1.0)
    assert datum.mean_25h(G, E, grid, t)[0] == 2.0
    G[: int(0.3 * len(G))] = np.nan
    assert np.isnan(datum.mean_25h(G, E, grid, t)[0])
