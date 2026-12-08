"""
Plot of the data quality metrics as a function of time (``sst1mpipe-data-quality --plot``): the value
of each metric of each chunk, the accepted range of the YAML config, the failed chunks and the good
time intervals, from the output files of sst1mpipe-data-quality (e.g. all the runs of a night).
"""
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import tables
from astropy.time import Time
from ctapipe.io import read_table

__all__ = ["accepted_range", "plot_quality"]

QUALITY_GROUP = "/dl1/monitoring/telescope/quality"
TEL_COLORS = {21: "#2a78d6", 22: "#eb6834"}


def accepted_range(metric):
    """(low, high) of the first criterion of a metric of the YAML config (same for all the telescopes)"""
    (kind, criterion), = metric["criteria"][0].items()
    if "Range" in kind:
        return criterion["min_value"][0][2], criterion["max_value"][0][2]
    threshold = criterion["threshold"][0][2]
    return (threshold, np.inf) if criterion["above"] else (-np.inf, threshold)


def _datetimes(time):
    return Time(time).utc.datetime


def plot_quality(files, metrics, output):
    """
    Plot the metrics (``MetricEvaluator.metrics`` of the YAML config, list of ``Metric`` dicts) of the
    quality files of sst1mpipe-data-quality as a function of time, saved in ``output``
    """
    fig, axes = plt.subplots(len(metrics), 1, figsize=(12, 2.1 * len(metrics)), sharex=True, squeeze=False)
    labels = set()
    for path in files:
        with tables.open_file(path) as h5file:
            tel_ids = [int(node._v_name[4:]) for node in h5file.get_node(f"{QUALITY_GROUP}/gti")]
        for tel_id in tel_ids:
            color = TEL_COLORS.get(tel_id, "gray")
            label = f"tel {tel_id}" if tel_id not in labels else None
            labels.add(tel_id)
            gti = read_table(path, f"{QUALITY_GROUP}/gti/tel_{tel_id:03d}")
            for ax, metric in zip(axes[:, 0], metrics, strict=True):
                for start, stop in zip(_datetimes(gti["start"]), _datetimes(gti["stop"]), strict=True):
                    ax.axvspan(start, stop, color=color, alpha=0.08, lw=0)
                result = read_table(path, f"{QUALITY_GROUP}/{metric['name']}/tel_{tel_id:03d}")
                start, stop = _datetimes(result["time_start"]), _datetimes(result["time_end"])
                value = np.asarray(result[metric["descriptor_column"]], dtype=float)
                failed = ~np.asarray(result["overall_pass"], dtype=bool)
                ax.hlines(value, start, stop, color=color, lw=2, label=label)
                ax.plot(start[failed], value[failed], "x", color="red", ms=6)
    for ax, metric in zip(axes[:, 0], metrics, strict=True):
        low, high = accepted_range(metric)
        ax.axhspan(low if np.isfinite(low) else ax.get_ylim()[0], high if np.isfinite(high) else ax.get_ylim()[1],
                   color="green", alpha=0.12, lw=0)
        ax.set_title(f"{metric['name']} ({metric['table_column']}): accepted [{low:g}, {high:g}]", fontsize=9, loc="left")
        ax.set_ylabel(metric["descriptor_column"], fontsize=8)
    axes[0, 0].legend(fontsize=8, loc="upper right")
    axes[-1, 0].xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
    axes[-1, 0].set_xlabel("time (UTC). Green band: accepted range, red x: failed chunk, shading: good time intervals")
    fig.tight_layout()
    fig.savefig(output, dpi=110)
    plt.close(fig)
