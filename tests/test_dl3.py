"""
DL3 files read with gammapy: synthetic GADF event lists indexed by gammapy, and the theta2 analysis
of get_theta2_from_dl3
"""
import astropy.units as u
import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from gammapy.data import DataStore
from gammapy.maps import MapAxis

from sst1mpipe.analysis.analysis import get_theta2_from_dl3

TARGET = SkyCoord(83.6331, 22.0145, unit="deg")
# wobble: pointing 0.4 deg from the target
POINTING = TARGET.directional_offset_by(90 * u.deg, 0.4 * u.deg)
N_SIGNAL, N_BACKGROUND = 300, 3000
T_START, DURATION = 1768946400.0, 1200.0  # unix s
OBS_IDS = (1, 2)


def events_table(obs_id, seed=1):
    """N_SIGNAL photons around the target (0.03 deg), N_BACKGROUND photons uniform within 1.5 deg of the pointing"""
    rng = np.random.default_rng(seed)
    signal = TARGET.directional_offset_by(
        rng.uniform(0, 360, N_SIGNAL) * u.deg, np.abs(rng.normal(0, 0.03, N_SIGNAL)) * u.deg
    )
    background = POINTING.directional_offset_by(
        rng.uniform(0, 360, N_BACKGROUND) * u.deg, np.sqrt(rng.uniform(0, 1.5**2, N_BACKGROUND)) * u.deg
    )
    n = N_SIGNAL + N_BACKGROUND
    table = Table({
        "EVENT_ID": np.arange(n),
        "TIME": np.sort(rng.uniform(0, DURATION, n)) * u.s,
        "RA": np.concatenate([signal.ra.deg, background.ra.deg]) * u.deg,
        "DEC": np.concatenate([signal.dec.deg, background.dec.deg]) * u.deg,
        "ENERGY": np.ones(n) * u.TeV,
    })
    table.meta.update({
        "EXTNAME": "EVENTS", "HDUCLASS": "GADF", "HDUDOC": "https://gamma-astro-data-formats.readthedocs.io",
        "HDUVERS": "0.3", "HDUCLAS1": "EVENTS", "OBS_ID": obs_id, "OBJECT": "Crab",
        "MJDREFI": int(Time(T_START, format="unix").mjd), "MJDREFF": Time(T_START, format="unix").mjd % 1,
        "TIMEUNIT": "s", "TIMESYS": "UTC", "TIMEREF": "LOCAL",
        "TSTART": 0.0, "TSTOP": DURATION, "ONTIME": DURATION, "LIVETIME": DURATION, "DEADC": 1.0,
        "RA_PNT": POINTING.ra.deg, "DEC_PNT": POINTING.dec.deg, "RA_OBJ": TARGET.ra.deg, "DEC_OBJ": TARGET.dec.deg,
        "OBS_MODE": "POINTING", "EQUINOX": 2000.0, "RADECSYS": "ICRS",
        "TELESCOP": "SST1M", "INSTRUME": "SST1M", "GEOLON": 14.78, "GEOLAT": 49.91, "ALTITUDE": 510.0,
    })
    return table


@pytest.fixture(scope="module")
def dl3_dir(tmp_path_factory):
    """DL3 directory: two observations of the same photon list (events only), with their index files"""
    directory = tmp_path_factory.mktemp("dl3")
    files = []
    for obs_id in OBS_IDS:
        files.append(directory / f"dl3_{obs_id}.fits")
        events = events_table(obs_id)
        gti = Table({"START": [0.0] * u.s, "STOP": [DURATION] * u.s}, meta={
            "EXTNAME": "GTI", "HDUCLASS": "GADF", "HDUCLAS1": "GTI",
            **{k: events.meta[k] for k in ("MJDREFI", "MJDREFF", "TIMEUNIT", "TIMESYS", "TIMEREF")},
        })
        fits.HDUList([fits.PrimaryHDU(), fits.table_to_hdu(events), fits.table_to_hdu(gti)]).writeto(files[-1])
    data_store = DataStore.from_events_files(files)
    data_store.hdu_table.write(directory / "hdu-index.fits.gz")
    data_store.obs_table.write(directory / "obs-index.fits.gz")
    return directory


def test_data_store(dl3_dir):
    data_store = DataStore.from_dir(dl3_dir)
    assert sorted(data_store.obs_table["OBS_ID"]) == list(OBS_IDS)
    np.testing.assert_allclose(data_store.obs_table["LIVETIME"], DURATION)
    observation = data_store.obs(OBS_IDS[0], required_irf="all-optional")
    assert len(observation.events.table) == N_SIGNAL + N_BACKGROUND
    assert observation.get_pointing_icrs(observation.tmid).separation(POINTING) < 1 * u.arcsec


def test_theta2_from_dl3(dl3_dir):
    theta2_axis = MapAxis.from_bounds(0, 0.5, nbin=10, interp="lin", unit="deg2")
    counts_on, counts_off, alpha, event_counts = get_theta2_from_dl3(
        dl3_dir, target_coords=TARGET, theta2_axis=theta2_axis, theta_cut=0.1 * u.deg,
    )
    n_obs = len(OBS_IDS)
    assert len(counts_on) == len(counts_off) == theta2_axis.nbin
    # first bin (theta < 0.22 deg): the signal and the background
    background_density = N_BACKGROUND / (np.pi * 1.5**2)  # per deg2
    expected_background = background_density * np.pi * 0.05
    assert counts_on[0] == pytest.approx(n_obs * (N_SIGNAL + expected_background), rel=0.1)
    # 5 OFF regions, background only in the first bin
    assert counts_off[0] / 5 == pytest.approx(n_obs * expected_background, rel=0.2)
    assert event_counts.N_excess == pytest.approx(n_obs * N_SIGNAL, rel=0.1)
    assert event_counts.significance_lima > 20
    assert 0.1 < alpha < 0.3
    assert event_counts.t_elapsed.to_value(u.s) == pytest.approx(n_obs * DURATION)

    # selection of the observations
    counts_on_1, *_ = get_theta2_from_dl3(
        dl3_dir, good_obsids=np.array(OBS_IDS[:1]), target_coords=TARGET,
        theta2_axis=theta2_axis, theta_cut=0.1 * u.deg,
    )
    np.testing.assert_array_equal(n_obs * np.asarray(counts_on_1), counts_on)
