"""sst1mpipe-data-quality: metrics of the monitoring files checked with the CTAO qualpipe (optional)"""
import re

import numpy as np
import pytest
import yaml
from ctapipe.core import ToolConfigurationError, run_tool
from ctapipe.io import read_table

pytest.importorskip("qualpipe")

from sst1mpipe.quality import CameraStatisticsAggregator, good_time_intervals, intersect_time_intervals  # noqa: E402
from sst1mpipe.scripts.sst1mpipe_data_quality_tool import DEFAULT_CONFIG_FILE, DataQualityTool  # noqa: E402

TEL_ID = 21
METRICS = ("pedestal_image_std_median", "voltage_drop_factor_mean", "nsb_rate_median", "live_fraction_min", "cosmic_rate_mean", "pedestal_rate_mean", "pedestal_survival_fraction_max", "raised_threshold_fraction_max", "outlier_pixels_percentage", "pointing_altitude_min", "moon_separation_min", "max_patch_rate_max", "sun_altitude_max", "n_sky_pedestals")


def run_data_quality(monitoring_file, output, *args, config=DEFAULT_CONFIG_FILE):
    tool = DataQualityTool()
    run_tool(tool, argv=[f"--input={monitoring_file}", f"--output={output}", f"--config={config}", *args], raises=True)
    return tool


def test_default_config(observation_monitoring, tmp_path):
    """
    the metrics of the default config pass on the monitoring file of a good observation run, but
    the number of sky pedestal events (40 in the truncated test run, at least 100 required)
    """
    output = tmp_path / "run.quality.h5"
    tool = run_data_quality(observation_monitoring[TEL_ID], output)
    assert {metric for metric, _ in tool.summary} == set(METRICS)
    for metric in METRICS:
        table = read_table(output, f"/dl1/monitoring/telescope/quality/{metric}/tel_{TEL_ID:03d}")
        assert len(table) > 0
        assert np.all(table["overall_pass"]) == (metric != "n_sky_pedestals")
    pedestals = read_table(output, f"/dl1/monitoring/telescope/quality/n_sky_pedestals/tel_{TEL_ID:03d}")
    assert len(pedestals) == 1 and pedestals["sum"][0] == 40
    # the pointing altitude is compared in deg
    altitude = read_table(output, f"/dl1/monitoring/telescope/quality/pointing_altitude_min/tel_{TEL_ID:03d}")["min"]
    assert np.all((altitude > 40) & (altitude < 90))
    # too few sky pedestal events: no good time interval in the run
    assert len(read_table(output, f"/dl1/monitoring/telescope/quality/gti/tel_{TEL_ID:03d}")) == 0
    # with at least 10 sky pedestal events required: one GTI from the first to the last chunk
    config = tmp_path / "config.yaml"
    config.write_text(DEFAULT_CONFIG_FILE.read_text().replace('[type, "*", 99.5]', '[type, "*", 9.5]'))
    output = tmp_path / "short_run.quality.h5"
    gti_file = tmp_path / "short_run.gti.fits"
    run_data_quality(observation_monitoring[TEL_ID], output, "--fail-on-bad-quality", f"--gti-file={gti_file}", config=config)
    gti = read_table(output, f"/dl1/monitoring/telescope/quality/gti/tel_{TEL_ID:03d}")
    assert len(gti) == 1 and gti["stop"][0] > gti["start"][0]
    assert 0 < gti["live_fraction"][0] <= 1
    # the same GTI in the GADF FITS file, read by gammapy
    from gammapy.data import GTI
    fits_gti = GTI.read(gti_file)
    np.testing.assert_allclose((fits_gti.time_start - gti["start"]).to_value("s"), 0, atol=1e-6)
    np.testing.assert_allclose((fits_gti.time_stop - gti["stop"]).to_value("s"), 0, atol=1e-6)
    # the monitoring data are copied in the output file
    coefficients = read_table(output, f"/dl1/monitoring/telescope/calibration/camera/coefficients/tel_{TEL_ID:03d}")
    assert len(coefficients) > 0


def test_stereo_gti(observation_monitoring, tmp_path):
    """stereo GTI: intersection of the GTIs of the telescopes"""
    (tel_a, file_a), (tel_b, file_b) = sorted(observation_monitoring.items())
    run_data_quality(file_a, tmp_path / "a.quality.h5")
    run_data_quality(file_b, tmp_path / "b.quality.h5", f"--DataQualityTool.stereo_quality_files={[str(tmp_path / 'a.quality.h5')]}")
    gti_a = read_table(tmp_path / "a.quality.h5", f"/dl1/monitoring/telescope/quality/gti/tel_{tel_a:03d}")
    gti_b = read_table(tmp_path / "b.quality.h5", f"/dl1/monitoring/telescope/quality/gti/tel_{tel_b:03d}")
    stereo = read_table(tmp_path / "b.quality.h5", "/dl1/monitoring/subarray/quality/gti")
    expected = intersect_time_intervals(gti_a, gti_b)
    assert len(stereo) == len(expected)
    np.testing.assert_allclose(stereo["start"].unix_tai, expected["start"].unix_tai)


def test_thresholds_from_yaml(observation_monitoring, tmp_path):
    """a stricter threshold in the YAML config fails the metric (--fail-on-bad-quality: error)"""
    config = yaml.safe_load(DEFAULT_CONFIG_FILE.read_text())
    metrics = config["MetricEvaluator"]["metrics"]
    noise = next(m["Metric"] for m in metrics if m["Metric"]["name"] == "pedestal_image_std_median")
    noise["criteria"] = [{"TelescopeRangeCriterion": {"min_value": [["type", "*", 0.0]], "max_value": [["type", "*", 0.1]]}}]
    config_file = tmp_path / "strict.yaml"
    config_file.write_text(yaml.safe_dump(config))

    tool = run_data_quality(observation_monitoring[TEL_ID], tmp_path / "a.quality.h5", config=config_file)
    n_passed, n_chunks = tool.summary["pedestal_image_std_median", f"SST-{TEL_ID:03d}"]
    assert n_chunks > 0 and n_passed == 0

    with pytest.raises(ToolConfigurationError, match="pedestal_image_std_median"):
        run_data_quality(observation_monitoring[TEL_ID], tmp_path / "b.quality.h5", "--fail-on-bad-quality", config=config_file)


def test_camera_statistics_aggregator():
    """statistics of all the rows and pixels of a chunk, NaN ignored"""
    from astropy.table import Table
    from astropy.time import Time

    import astropy.units as u

    data = np.array([[1.0, 2.0, np.nan], [3.0, 4.0, 5.0]]) * u.MHz
    table = Table({"time": Time([0, 1], format="unix"), "event_id": [1, 2], "std": data})
    result = CameraStatisticsAggregator(chunking_type="SizeChunking")(table, col_name="std")
    # one chunk of the two rows (SizeChunking.chunk_size larger than the table)
    assert len(result) == 1
    assert result["median"][0] == 3.0 and result["min"][0] == 1.0 and result["max"][0] == 5.0
    # no unit: compared with the plain numbers of the YAML criteria (qualpipe refuses MHz vs number)
    assert result["median"].unit is None


def test_good_time_intervals():
    from astropy.table import Table
    from astropy.time import Time

    def results(starts, passes):
        starts = np.array(starts, dtype=float)
        return Table(dict(time_start=Time(starts, format="unix_tai"), time_end=Time(starts + 10, format="unix_tai"), overall_pass=passes))

    # metric 1: bad 10-20; metric 2: no chunk 10-30 (e.g. no pedestal events), bad 40-50
    metric_1 = results([0, 10, 20, 30, 40, 50], [True, False, True, True, True, True])
    metric_2 = results([0, 30, 40, 50], [True, True, False, True])
    gti = good_time_intervals([metric_1, metric_2], tolerance=1.0)
    assert np.allclose(gti["start"].unix_tai, [0, 30, 50]) and np.allclose(gti["stop"].unix_tai, [10, 40, 60])
    # gaps between the passing chunks shorter than the tolerance are merged
    gti = good_time_intervals([results([0, 11, 22], [True, True, True])], tolerance=2.0)
    assert np.allclose(gti["start"].unix_tai, [0]) and np.allclose(gti["stop"].unix_tai, [32])
    stereo = intersect_time_intervals(gti, good_time_intervals([results([5, 15], [True, True])], tolerance=0.0))
    assert np.allclose(stereo["start"].unix_tai, [5]) and np.allclose(stereo["stop"].unix_tai, [25])



def test_plot(observation_monitoring, tmp_path):
    """--plot: metrics as a function of time at the end of the tool, with the stereo quality files"""
    (_, file_a), (_, file_b) = sorted(observation_monitoring.items())
    run_data_quality(file_a, tmp_path / "a.quality.h5")
    plot = tmp_path / "b.pdf"
    run_data_quality(file_b, tmp_path / "b.quality.h5", f"--plot={plot}",
                     f"--DataQualityTool.stereo_quality_files={[str(tmp_path / 'a.quality.h5')]}")
    # 13 metrics: 4 pages of at most 4 metrics, and the page of the good time intervals
    assert len(re.findall(rb"/Type /Page\b(?!s)", plot.read_bytes())) == 5
