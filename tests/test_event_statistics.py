import astropy.units as u
import numpy as np

from sst1mpipe.monitoring import compute_event_rates, compute_pedestal_statistics


def test_compute_event_rates():
    # 100 Hz of camera events during 20 s, one event in two not recorded, one in ten a pedestal
    number = np.arange(0, 2000, 2)
    time = 1e9 + number / 100.0
    table = compute_event_rates(time, number, number % 20 != 0, chunk_duration=10 * u.s)
    assert len(table) == 2
    np.testing.assert_allclose(table["live_fraction"], 0.5)
    np.testing.assert_allclose(table["cosmic_rate"].to_value(u.Hz), 450 / (9.98 * 0.5))
    np.testing.assert_allclose(table["pedestal_rate"].to_value(u.Hz), 50 / 9.98)
    assert np.all(table["is_valid"])
    assert list(table["event_id_start"]) == [0, 1000]


def test_compute_pedestal_statistics():
    time = np.arange(250.0)
    table = compute_pedestal_statistics(time, np.arange(250), time % 10 == 0, np.full(250, 0.2), chunk_size=100)
    assert list(table["n_pedestals"]) == [100, 100, 50]
    np.testing.assert_allclose(table["pedestal_survival_fraction"], 0.1)
    np.testing.assert_allclose(table["raised_threshold_fraction"], 0.2)
    assert list(table["is_valid"]) == [True, True, False]



def test_compute_event_rates_patches():
    # patch 3 in every event, patch 7 in one event in five
    number = np.arange(0, 2000, 2)
    time = 1e9 + number / 100.0
    patches = np.zeros((len(number), 432), dtype=bool)
    patches[:, 3] = True
    patches[::5, 7] = True
    table = compute_event_rates(time, number, np.ones(len(number), bool), 10 * u.s, patches)
    live = table["live_time"][:, None]
    np.testing.assert_allclose(table["patch_rate"][:, 3], 500 / live[:, 0])
    np.testing.assert_allclose(table["patch_rate"][:, 7], 100 / live[:, 0])
    np.testing.assert_allclose(table["max_patch_rate"], table["patch_rate"][:, 3])
