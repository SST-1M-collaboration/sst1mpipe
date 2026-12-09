"""
Data quality of a SST-1M run (tool sst1mpipe-data-quality): the metrics of the monitoring file of
sst1mpipe-monitoring checked against thresholds with the CTAO qualpipe ``MetricEvaluator``
(qualpipe-evaluate-metric).

The metrics and their criteria are configured in YAML (``MetricEvaluator.metrics``), e.g. the
default configuration ``sst1mpipe/resources/config/sst1mpipe_data_quality_config.yaml``: noise of the
pixels (std of the pedestal images), NSB rate, voltage drop correction factor, percentage of outlier pixels and
altitude of the pointing. Each metric computes a statistic per chunk of rows of a monitoring table
(qualpipe descriptor or ctapipe aggregator, e.g. the sst1mpipe `CameraStatisticsAggregator`) and checks
it with the criteria (``TelescopeRangeCriterion``, ``TelescopeThresholdCriterion``, ...). The
``input_source`` is a ctapipe ``TelescopeMonitoringType`` (e.g. ``camera/coefficients``) or the HDF5
group of a table per telescope (``/r0/monitoring/...``, ``tel_XXX`` added).

The output file is a copy of the monitoring file with the results of the metrics, one row per chunk
with the pass/fail of each criterion, in ``/dl1/monitoring/telescope/quality/<metric>/tel_XXX``. A
summary of the metrics is logged; with ``--fail-on-bad-quality``, the tool exits with an error if a
chunk of a metric fails its criteria.

qualpipe is an optional dependency (``pip install sst1mpipe[quality]``).

Usage::

    sst1mpipe-data-quality --input SST1M1_20260120_1179.monitoring.h5 \\
        --output SST1M1_20260120_1179.quality.h5 \\
        --config sst1mpipe/resources/config/sst1mpipe_data_quality_config.yaml \\
        --plot SST1M1_20260120_1179.quality.pdf
"""
import tables
from ctapipe.core import ToolConfigurationError
from collections import defaultdict

import astropy.units as u
from astropy.time import Time
from gammapy.data import GTI


import numpy as np
from ctapipe.io import read_table, write_table
from ctapipe.core.traits import Bool, Float, List, Path, flag

try:
    from qualpipe.tools.metric_evaluator import MetricEvaluator
except ImportError as error:  # pragma: no cover - depends on the installation
    raise ImportError(
        "sst1mpipe-data-quality needs the CTAO qualpipe: pip install sst1mpipe[quality]"
    ) from error

# the sst1mpipe aggregators, found by name by the qualpipe metrics
from sst1mpipe.io import R0_EVENT_RATE_GROUP
from sst1mpipe.quality import CameraStatisticsAggregator  # noqa: F401
from sst1mpipe.quality import good_time_intervals, intersect_time_intervals, plot_quality
from sst1mpipe.resources import CONFIG_DIR

__all__ = ["DataQualityTool", "DEFAULT_CONFIG_FILE", "main"]

DEFAULT_CONFIG_FILE = CONFIG_DIR / "sst1mpipe_data_quality_config.yaml"
TEL_GTI_GROUP = "/dl1/monitoring/telescope/quality/gti"
STEREO_GTI_TABLE = "/dl1/monitoring/subarray/quality/gti"
#: reference of the times of the GTI FITS file (MJDREF of the DL3 files, TT)
GTI_TIME_REFERENCE = Time(51910, format="mjd", scale="tt")


class DataQualityTool(MetricEvaluator):
    """Data quality metrics of the monitoring file of a SST-1M run, checked with the CTAO qualpipe"""

    name = "sst1mpipe-data-quality"
    description = __doc__
    examples = (
        "sst1mpipe-data-quality -i run.monitoring.h5 -o run.quality.h5"
        f" --config {DEFAULT_CONFIG_FILE}"
    )

    fail_on_bad_quality = Bool(
        False, help="Exit with an error if a chunk of a metric fails its criteria"
    ).tag(config=True)

    gti_tolerance = Float(
        10.0, min=0, help="Maximum gap (s) between two passing chunks of a metric merged in one good time interval",
    ).tag(config=True)

    plot = Path(
        None, allow_none=True, directory_ok=False,
        help="PDF file of the plots of the metrics as a function of time, with the stereo_quality_files",
    ).tag(config=True)

    gti_file = Path(
        None, allow_none=True, directory_ok=False,
        help=(
            "FITS file of the good time intervals, GTI HDU of the gamma-astro-data-formats (START, STOP in s"
            " since MJDREF 51910 TT, read by gammapy GTI.read): the stereo GTI with the stereo_quality_files,"
            " else the GTI of the telescope"
        ),
    ).tag(config=True)

    stereo_quality_files = List(
        Path(exists=True, directory_ok=False),
        default_value=[],
        help=(
            "Quality files of sst1mpipe-data-quality of the other telescopes of a stereo run: the stereo GTI,"
            f" intersection of the GTIs of the telescopes, is written in {STEREO_GTI_TABLE}"
        ),
    ).tag(config=True)

    aliases = {**MetricEvaluator.aliases, "plot": "DataQualityTool.plot", "gti-file": "DataQualityTool.gti_file"}

    flags = {
        **MetricEvaluator.flags,
        **flag(
            "fail-on-bad-quality",
            "DataQualityTool.fail_on_bad_quality",
            "Exit with an error if a metric fails its criteria",
            "Only log the metrics which fail their criteria",
        ),
    }

    def _monitoring_exists(self):
        exists = super()._monitoring_exists()

        def exists_or_table(key):
            tel_id, source, _ = key
            if not source.startswith("/"):
                return exists(key)
            with tables.open_file(self.input_url) as h5file:
                return f"{source}/tel_{tel_id:03d}" in h5file

        return exists_or_table

    def _read_data(self, metric, tel_id=None):
        # an input_source starting with "/" is the HDF5 group of a table per telescope of the
        # monitoring file, e.g. the statistics of the ADC samples of the pedestal events in
        # /r0/monitoring/..., which the ctapipe monitoring source does not read
        if metric.input_source.startswith("/") and metric.telescope_specific:
            table = read_table(self.input_url, f"{metric.input_source}/tel_{tel_id:03d}")
        else:
            table = super()._read_data(metric, tel_id)
        # angles (e.g. the pointing altitude, in rad in the monitoring file) in deg for the YAML thresholds
        for name in table.colnames:
            unit = getattr(table[name], "unit", None)
            if unit is not None and unit.physical_type == "angle":
                table[name] = table[name].to(u.deg)
        return table

    def finish(self):
        super().finish()
        self.write_good_time_intervals()
        self.summary = self.quality_summary()
        if self.plot is not None:
            pages = plot_quality([self.output_path, *self.stereo_quality_files], [m["Metric"] for m in self.metrics], self.plot)
            self.log.info("Metrics plotted in %s (%d pages)", self.plot, pages)
        failed = []
        for (metric, element), (n_passed, n_chunks) in self.summary.items():
            if n_passed < n_chunks:
                failed.append(f"{metric} ({element})")
                self.log.warning("%s (%s): %d / %d chunks pass the criteria", metric, element, n_passed, n_chunks)
            else:
                self.log.info("%s (%s): all %d chunks pass the criteria", metric, element, n_chunks)
        if failed and self.fail_on_bad_quality:
            raise ToolConfigurationError(f"Bad data quality of {self.input_url}: {', '.join(failed)}")

    def write_good_time_intervals(self):
        """
        GTI of each telescope (`~sst1mpipe.quality.good_time_intervals`), with the mean live fraction
        of the event rates in each interval, and the stereo GTI with the stereo_quality_files
        """
        # results of the telescope metrics by telescope id (element e.g. SST-021)
        results = defaultdict(list)
        for element_tables in self.results.values():
            for element, table in element_tables.items():
                if element.rsplit("-", 1)[-1].isdigit():
                    results[int(element.rsplit("-", 1)[-1])].append(table)
        gtis = []
        for tel_id, tel_results in sorted(results.items()):
            gti = good_time_intervals(tel_results, self.gti_tolerance)
            gti["live_fraction"] = self.live_fraction(tel_id, gti)
            write_table(gti, self.output_path, f"{TEL_GTI_GROUP}/tel_{tel_id:03d}", overwrite=True)
            self.log.info("Telescope %d: %d good time intervals, %.1f s", tel_id, len(gti), np.sum(gti["stop"].unix_tai - gti["start"].unix_tai))
            gtis.append(gti)
        for path in self.stereo_quality_files:
            with tables.open_file(path) as h5file:
                names = [node._v_name for node in h5file.get_node(TEL_GTI_GROUP)]
            gtis += [read_table(path, f"{TEL_GTI_GROUP}/{name}") for name in names]
        gti = gtis[0] if gtis else None
        if self.stereo_quality_files and gtis:
            gti = intersect_time_intervals(*gtis)
            write_table(gti, self.output_path, STEREO_GTI_TABLE, overwrite=True)
            self.log.info("Stereo: %d good time intervals, %.1f s", len(gti), np.sum(gti["stop"].unix_tai - gti["start"].unix_tai))
        if self.gti_file is not None and gti is not None:
            # same time reference as the DL3 files
            GTI.create(gti["start"], gti["stop"], reference_time=GTI_TIME_REFERENCE).write(self.gti_file, overwrite=True)
            self.log.info("Good time intervals written in %s", self.gti_file)

    def live_fraction(self, tel_id, gti):
        """Mean live fraction of the chunks of the event rates in each interval (weighted by their overlap with it), NaN without"""
        path = f"{R0_EVENT_RATE_GROUP}/tel_{tel_id:03d}"
        with tables.open_file(self.input_url) as h5file:
            if path not in h5file:
                return np.full(len(gti), np.nan)
        rates = read_table(self.input_url, path)
        start, stop = rates["time_start"].unix_tai, rates["time_end"].unix_tai
        fraction = np.asarray(rates["live_fraction"])
        result = []
        for s, e in zip(gti["start"].unix_tai, gti["stop"].unix_tai, strict=True):
            overlap = np.clip(np.minimum(stop, e) - np.maximum(start, s), 0, None)
            mask = (overlap > 0) & np.isfinite(fraction)
            result.append(np.average(fraction[mask], weights=overlap[mask]) if mask.any() else np.nan)
        return np.array(result)

    def quality_summary(self):
        """
        Number of chunks which pass all the criteria and number of chunks, by (metric name, element),
        the element being e.g. SST-021 for a telescope metric
        """
        return {
            (metric, element): (int(table["overall_pass"].sum()), len(table))
            for metric, tables in self.results.items()
            for element, table in tables.items()
        }


def main():
    tool = DataQualityTool()
    tool.run()


if __name__ == "__main__":
    main()
