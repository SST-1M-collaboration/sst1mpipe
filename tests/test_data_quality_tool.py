"""sst1mpipe-data-quality: metrics of the monitoring files checked with the CTAO qualpipe (optional)"""
import numpy as np
import pytest
import yaml
from ctapipe.core import ToolConfigurationError, run_tool
from ctapipe.io import read_table

pytest.importorskip("qualpipe")

from conftest import OBSERVATION_RUNS, monitoring_source_args, run_process  # noqa: E402
from sst1mpipe.quality import CameraStatisticsAggregator  # noqa: E402
from sst1mpipe.resources import CONFIG_DIR  # noqa: E402
from sst1mpipe.scripts.sst1mpipe_data_quality_tool import DEFAULT_CONFIG_FILE, DataQualityTool  # noqa: E402

TEL_ID = 21
METRICS = ("pedestal_image_std_median", "voltage_drop_factor_mean", "nsb_rate_median", "live_fraction_min", "cosmic_rate_mean", "outlier_pixels_percentage", "pointing_altitude_min")


def run_data_quality(monitoring_file, output, *args, config=DEFAULT_CONFIG_FILE):
    tool = DataQualityTool()
    run_tool(tool, argv=[f"--input={monitoring_file}", f"--output={output}", f"--config={config}", *args], raises=True)
    return tool


def test_default_config(observation_monitoring, tmp_path):
    """the metrics of the default config pass on the monitoring file of a good observation run"""
    output = tmp_path / "run.quality.h5"
    tool = run_data_quality(observation_monitoring[TEL_ID], output, "--fail-on-bad-quality")
    assert {metric for metric, _ in tool.summary} == set(METRICS)
    for metric in METRICS:
        table = read_table(output, f"/dl1/monitoring/telescope/quality/{metric}/tel_{TEL_ID:03d}")
        assert len(table) > 0
        assert np.all(table["overall_pass"])
    # the monitoring data are copied in the output file
    coefficients = read_table(output, f"/dl1/monitoring/telescope/calibration/camera/coefficients/tel_{TEL_ID:03d}")
    assert len(coefficients) > 0


def test_dl1_config(observation_monitoring, tmp_path):
    """statistics of the cleaning of the pedestal events of the DL1 file of sst1mpipe-process"""
    dl1 = tmp_path / "events.dl1.h5"
    run_process(OBSERVATION_RUNS[TEL_ID]["path"], dl1, *monitoring_source_args(observation_monitoring[TEL_ID]))
    output = tmp_path / "events.dl1_quality.h5"
    tool = run_data_quality(dl1, output, config=CONFIG_DIR / "sst1mpipe_data_quality_dl1_config.yaml")
    assert {metric for metric, _ in tool.summary} == {"pedestal_survival_fraction_max", "raised_threshold_fraction_max"}
    for metric, _ in tool.summary:
        assert len(read_table(output, f"/dl1/monitoring/telescope/quality/{metric}/tel_{TEL_ID:03d}")) > 0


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

    data = np.array([[1.0, 2.0, np.nan], [3.0, 4.0, 5.0]])
    table = Table({"time": Time([0, 1], format="unix"), "event_id": [1, 2], "std": data})
    result = CameraStatisticsAggregator(chunking_type="SizeChunking")(table, col_name="std")
    # one chunk of the two rows (SizeChunking.chunk_size larger than the table)
    assert len(result) == 1
    assert result["median"][0] == 3.0 and result["min"][0] == 1.0 and result["max"][0] == 5.0
