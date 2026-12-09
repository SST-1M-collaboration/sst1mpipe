"""
Data quality of the SST-1M monitoring data with the CTAO qualpipe (optional dependency).

The metrics and their criteria (thresholds) are configured in YAML, see
``sst1mpipe/resources/config/sst1mpipe_data_quality_config.yaml`` and ``sst1mpipe-data-quality``.
"""
from .aggregators import CameraStatisticsAggregator
from .gti import good_time_intervals, intersect_time_intervals
from .plot import plot_quality

__all__ = ["CameraStatisticsAggregator", "good_time_intervals", "intersect_time_intervals", "plot_quality"]
