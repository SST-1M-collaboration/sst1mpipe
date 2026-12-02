"""
Data quality of a SST-1M run (tool sst1mpipe-data-quality): the metrics of the monitoring file of
sst1mpipe-monitoring checked against thresholds with the CTAO qualpipe ``MetricEvaluator``
(qualpipe-evaluate-metric).

The metrics and their criteria are configured in YAML (``MetricEvaluator.metrics``), e.g. the
default configuration ``sst1mpipe/resources/config/sst1mpipe_data_quality_config.yaml``: noise of the
pixels (std of the pedestal images), voltage drop correction factor, percentage of outlier pixels and
altitude of the pointing. Each metric computes a statistic per chunk of rows of a monitoring table
(qualpipe descriptor or ctapipe aggregator, e.g. the sst1mpipe `CameraStatisticsAggregator`) and checks
it with the criteria (``TelescopeRangeCriterion``, ``TelescopeThresholdCriterion``, ...).

The output file is a copy of the monitoring file with the results of the metrics, one row per chunk
with the pass/fail of each criterion, in ``/dl1/monitoring/telescope/quality/<metric>/tel_XXX``. A
summary of the metrics is logged; with ``--fail-on-bad-quality``, the tool exits with an error if a
chunk of a metric fails its criteria.

qualpipe is an optional dependency (``pip install sst1mpipe[quality]``).

Usage::

    sst1mpipe-data-quality --input SST1M1_20260120_1179.monitoring.h5 \\
        --output SST1M1_20260120_1179.quality.h5 \\
        --config sst1mpipe/resources/config/sst1mpipe_data_quality_config.yaml
"""
from ctapipe.core import ToolConfigurationError
from ctapipe.core.traits import Bool, flag

try:
    from qualpipe.tools.metric_evaluator import MetricEvaluator
except ImportError as error:  # pragma: no cover - depends on the installation
    raise ImportError(
        "sst1mpipe-data-quality needs the CTAO qualpipe: pip install sst1mpipe[quality]"
    ) from error

# the sst1mpipe aggregators, found by name by the qualpipe metrics
from sst1mpipe.quality import CameraStatisticsAggregator  # noqa: F401
from sst1mpipe.resources import CONFIG_DIR

__all__ = ["DataQualityTool", "DEFAULT_CONFIG_FILE", "main"]

DEFAULT_CONFIG_FILE = CONFIG_DIR / "sst1mpipe_data_quality_config.yaml"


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

    flags = {
        **MetricEvaluator.flags,
        **flag(
            "fail-on-bad-quality",
            "DataQualityTool.fail_on_bad_quality",
            "Exit with an error if a metric fails its criteria",
            "Only log the metrics which fail their criteria",
        ),
    }

    def finish(self):
        super().finish()
        self.summary = self.quality_summary()
        failed = []
        for (metric, element), (n_passed, n_chunks) in self.summary.items():
            if n_passed < n_chunks:
                failed.append(f"{metric} ({element})")
                self.log.warning("%s (%s): %d / %d chunks pass the criteria", metric, element, n_passed, n_chunks)
            else:
                self.log.info("%s (%s): all %d chunks pass the criteria", metric, element, n_chunks)
        if failed and self.fail_on_bad_quality:
            raise ToolConfigurationError(f"Bad data quality of {self.input_url}: {', '.join(failed)}")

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
