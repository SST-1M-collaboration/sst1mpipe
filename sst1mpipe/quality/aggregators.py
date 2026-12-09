"""Aggregators of the data quality metrics of the SST-1M cameras (qualpipe descriptors)"""
import numpy as np
from ctapipe.monitoring.aggregator import BaseAggregator

__all__ = ["CameraStatisticsAggregator"]


class CameraStatisticsAggregator(BaseAggregator):
    """
    Statistics over the whole camera of each chunk: the values of all the rows of the chunk and
    all the pixels (and channels) in a single sample, the NaN values (e.g. the outlier pixels of
    the pixel statistics) ignored.

    Columns ``mean``, ``median``, ``std``, ``min``, ``max`` and ``sum``: one scalar per chunk, so that a
    qualpipe criterion checks a camera-wide value (e.g. the median noise of the pixels) instead of
    every pixel.
    """

    _COLUMNS = ("mean", "median", "std", "min", "max", "sum")

    def _add_result_columns(self, data, masked_elements_of_sample, results_dict):
        values = np.asarray(data, dtype=np.float64)
        if masked_elements_of_sample is not None:
            mask = np.broadcast_to(masked_elements_of_sample, values.shape)
            values = np.where(mask, np.nan, values)
        values = values[np.isfinite(values)]
        if len(values) == 0:
            for name in self._COLUMNS:
                results_dict[name].append(np.nan)
            return
        results_dict["mean"].append(values.mean())
        results_dict["median"].append(np.median(values))
        results_dict["std"].append(values.std())
        results_dict["min"].append(values.min())
        results_dict["max"].append(values.max())
        results_dict["sum"].append(values.sum())

    def _set_result_units(self, table, unit):
        # no unit: the thresholds of the YAML config are plain numbers (in the unit of the input
        # column, e.g. MHz, Hz, rad), qualpipe refuses to compare a quantity with a plain number
        pass
