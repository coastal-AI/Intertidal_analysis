"""The delay fit of pyintertidal.tide_estimators: bank, sections, smoothing and the likelihood fit."""
import numpy as np
import pandas as pd

from pyintertidal import tide_estimators as te


def test_shift_bank_is_exact_on_its_shifts_and_linear_between():
    series = np.array([[0.0, 1.0], [2.0, 3.0], [4.0, 5.0]])
    bank = te.ShiftBank([30.0, 0.0, 15.0], series[[2, 0, 1]])   # given out of order
    assert np.array_equal(bank.at(15.0), series[1])
    assert np.allclose(bank.at(7.5), [1.0, 2.0])
    assert np.array_equal(bank.at(100.0), series[2])       # clipped to the bank


def test_sections_merge_thin_ones():
    s = np.concatenate([np.full(600, 1.0), np.full(100, 4.0), np.full(700, 7.5), [np.nan]])
    edges, centres, section = te.make_bands_fixed(s, 3.0, 500)
    assert len(centres) == 2                                # the thin 3-6 km section joined the next one
    assert section[-1] == -1 and set(section[:-1]) == {0, 1}
    assert centres[0] == 1.0


def test_smooth_profile_is_anchored_monotone_and_nan_safe():
    s = np.array([0.0, 2.0, 5.0, 9.0, np.nan])
    tau = te.smooth_lag_profile([2.0, 5.0, 9.0], [5.0, 3.0, 30.0], s, bandwidth_km=3.0)
    assert np.isnan(tau[-1]) and np.all(np.diff(tau[:4]) >= 0) and np.all(tau[:4] >= 0)


def test_the_fit_recovers_a_known_delay():
    rng = np.random.default_rng(5)
    times = pd.date_range("2024-01-01", periods=160, freq="17h")
    hours = (times - times[0]) / pd.Timedelta("1h")

    def level(delay_min):                                   # an M2-like tide read delay_min earlier
        return 1.5 * np.sin(2 * np.pi * (hours - delay_min / 60.0) / 12.42)

    taus = [-45.0, -30.0, -15.0, 0.0, 15.0, 30.0, 45.0, 60.0, 75.0, 90.0]
    bank = te.ShiftBank(taus, [level(tau) for tau in taus])
    n_px = 400
    z = rng.uniform(-1.2, 1.2, 2 * n_px)
    section = np.repeat([0, 1], n_px)
    true_delay = np.where(section == 0, 0.0, 45.0)
    h = np.stack([level(d) for d in true_delay], axis=1)    # (scenes, pixels)
    wet = h > z[None, :]
    clear = rng.random(wet.shape) > 0.1
    fit = te.m2a_rasch(wet, clear, bank, section, [1.0, 4.0], 2, sg_grid=(0.06, 0.1, 0.15),
                       tau_bounds=(-45.0, 90.0), rng=np.random.default_rng(1))
    assert fit["tau"][0] == 0.0 and abs(fit["tau"][1] - 45.0) < 5.0
