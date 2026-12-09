"""
Plots of the data quality metrics as a function of time (``sst1mpipe-data-quality --plot``), from the
output files of sst1mpipe-data-quality (e.g. all the runs of a night):

- pages of at most `MAX_METRICS_PER_PAGE` metrics: for each metric, the value of each chunk with the
  accepted range of the YAML config (green band, dashed limits with their values) and the failed
  chunks, and below it a thin panel with the chunks passing the criteria, in the color of the telescope
- a last page with the good time intervals of each telescope in its color, the observation time, the GTI
  time and their ratio
"""
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import tables
from astropy.time import Time
from astropy.table import QTable
from ctapipe.io import read_table

from .gti import intersect_time_intervals

__all__ = ["accepted_range", "plot_quality"]

QUALITY_GROUP = "/dl1/monitoring/telescope/quality"
TEL_COLORS = {21: "#2a78d6", 22: "#eb6834"}
MAX_METRICS_PER_PAGE = 4

#: y axis of the metrics: label with unit, factor applied to the values (and limits), limits, log scale
PLOT_STYLE = {
    "pedestal_image_std_median": ("pedestal std [p.e.]", 1, (0, 5), False),
    "voltage_drop_factor_mean": ("voltage drop factor", 1, (1, 2), False),
    "nsb_rate_median": ("NSB rate [MHz]", 1, (0, 1000), False),
    "live_fraction_min": ("live fraction", 1, (1e-1, 1), True),
    "pedestal_rate_mean": ("pedestal rate [Hz]", 1, (80, 120), False),
    "cosmic_rate_mean": ("cosmic rate [Hz]", 1, (10, 1e5), True),
    "n_sky_pedestals": ("sky pedestals", 1, (0, 2000), False),
    "max_patch_rate_max": ("max patch rate [Hz]", 1, (50, 200), False),
    "pedestal_survival_fraction_max": ("pedestal survival [%]", 100, (0, 10), False),
    "raised_threshold_fraction_max": ("raised thresholds [%]", 100, (0, 10), False),
    "outlier_pixels_percentage": ("outlier pixels [%]", 1, (0, 15), False),
    "pointing_altitude_min": ("pointing alt. [deg]", 1, (0, 90), False),
    "moon_separation_min": ("Moon separation [deg]", 1, (10, 180), False),
    "sun_altitude_max": ("Sun altitude [deg]", 1, (-90, 0), False),
}


def accepted_range(metric):
    """(low, high) of the first criterion of a metric of the YAML config (same for all the telescopes)"""
    (kind, criterion), = metric["criteria"][0].items()
    if "Range" in kind:
        return criterion["min_value"][0][2], criterion["max_value"][0][2]
    threshold = criterion["threshold"][0][2]
    return (threshold, np.inf) if criterion["above"] else (-np.inf, threshold)


def _datetimes(time):
    return Time(time).utc.datetime


def _read(files):
    """{tel_id: [(gti, {metric: result})]} of the quality files"""
    data = {}
    for path in files:
        with tables.open_file(path) as h5file:
            tel_ids = [int(node._v_name[4:]) for node in h5file.get_node(f"{QUALITY_GROUP}/gti")]
            names = [node._v_name for node in h5file.get_node(QUALITY_GROUP) if node._v_name != "gti"]
        for tel_id in tel_ids:
            gti = read_table(path, f"{QUALITY_GROUP}/gti/tel_{tel_id:03d}")
            results = {name: read_table(path, f"{QUALITY_GROUP}/{name}/tel_{tel_id:03d}") for name in names}
            data.setdefault(tel_id, []).append((gti, results))
    return data


def _duration(seconds):
    return f"{seconds:.1f} s" if seconds < 120 else f"{seconds / 60:.1f} min"


def _validity_axis(ax, tel_ids):
    ax.set_ylim(-0.5, len(tel_ids) - 0.5)
    ax.margins(y=0)
    ax.set_yticks(range(len(tel_ids)), [f"tel {tel_id}" for tel_id in tel_ids], fontsize=14)
    ax.tick_params(axis="y", length=0)


def _finish(fig, axes, pdf):
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m-%d %H:%M"))
    plt.setp(axes[-1].get_xticklabels(), rotation=45, ha="right", rotation_mode="anchor")
    axes[-1].set_xlabel("time [UTC]", fontsize=14)
    fig.align_ylabels(axes)
    axes[-1].tick_params(axis="x", labelsize=14)
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def plot_quality(files, metrics, output):
    """
    Plot the metrics (``MetricEvaluator.metrics`` of the YAML config, list of ``Metric`` dicts) of the
    quality files of sst1mpipe-data-quality as a function of time, in the PDF file ``output``: one page
    per `MAX_METRICS_PER_PAGE` metrics, and a last page with the good time intervals

    Returns
    -------
    int
        number of pages
    """
    data = _read(files)
    tel_ids = sorted(data)
    with PdfPages(output) as pdf:
        _plot_pages(data, tel_ids, metrics, pdf)
        _plot_gti(data, tel_ids, pdf)
    return len(range(0, len(metrics), MAX_METRICS_PER_PAGE)) + 1


def _plot_pages(data, tel_ids, metrics, pdf):
    pages = [metrics[i:i + MAX_METRICS_PER_PAGE] for i in range(0, len(metrics), MAX_METRICS_PER_PAGE)]
    for page in pages:
        ratios = [r for _ in page for r in (4, 0.4)]
        fig, axes = plt.subplots(len(ratios), 1, figsize=(12, 0.9 * sum(ratios)), sharex=True,
                                 gridspec_kw=dict(height_ratios=ratios, hspace=0))
        for metric, ax, valid_ax in zip(page, axes[::2], axes[1::2], strict=True):
            name = metric["name"]
            ylabel, factor, ylim, log = PLOT_STYLE.get(name, (name, 1, None, False))
            if log:
                ax.set_yscale("log")
                ax.yaxis.set_minor_formatter(plt.NullFormatter())  # labels of the minor ticks overlap on short ranges
            low, high = (factor * limit for limit in accepted_range(metric))
            for tel_id in tel_ids:
                color = TEL_COLORS.get(tel_id, "gray")
                for _, results in data[tel_id]:
                    result = results[name]
                    start, stop = _datetimes(result["time_start"]), _datetimes(result["time_end"])
                    value = factor * np.asarray(result[metric["descriptor_column"]], dtype=float)
                    if ylim is not None:
                        # values out of the axis drawn on its edge
                        value = np.clip(value, *ylim)
                    passed = np.asarray(result["overall_pass"], dtype=bool)
                    ax.hlines(value, start, stop, color=color, lw=2)
                    ax.plot(start[~passed], value[~passed], "x", color="red", ms=5)
                    for begin, end in zip(start[passed], stop[passed], strict=True):
                        valid_ax.axvspan(begin, end, color=color, alpha=0.6, lw=0)
            if ylim is not None:
                ax.set_ylim(*ylim)
            bottom, top = ax.get_ylim()
            ax.axhspan(max(low, bottom), min(high, top), color="green", alpha=0.12, lw=0)
            for limit in (low, high):
                if bottom <= limit <= top:
                    ax.axhline(limit, color="green", ls="--", lw=1)
                    # inside the band: below the upper limit, above the lower one
                    ax.annotate(f"{limit:g}", (0.003, limit), xycoords=("axes fraction", "data"),
                                color="green", fontsize=14, va="top" if limit == high else "bottom")
            ax.set_ylabel(ylabel, fontsize=14)
            ax.tick_params(axis="y", labelsize=14)
            valid_ax.set_yticks([])
            valid_ax.set_ylabel("valid", fontsize=14, rotation=0, ha="right", va="center")
        for tel_id in tel_ids:
            axes[0].plot([], [], color=TEL_COLORS.get(tel_id, "gray"), lw=2, label=f"tel {tel_id}")
        axes[0].plot([], [], "x", color="red", label="failed chunk")
        axes[0].fill_between([], [], color="green", alpha=0.12, label="accepted range")
        axes[0].legend(fontsize=14, loc="upper right", ncol=len(tel_ids) + 2)
        _finish(fig, axes, pdf)


def _intervals(start, stop):
    if len(start) == 0:
        empty = Time([], format="unix_tai")
        return QTable(dict(start=empty, stop=empty))
    return QTable(dict(start=Time(start), stop=Time(stop)))


def _total(intervals):
    return float(np.sum((intervals["stop"] - intervals["start"]).to_value("s"))) if len(intervals) else 0.0


def _plot_gti(data, tel_ids, pdf):
    """GTI of each telescope in its color and the stereo GTI (intersection) in black, with the GTI and observation times"""
    rows = {}
    for tel_id in tel_ids:
        gtis, observations = [], []
        for gti, results in data[tel_id]:
            chunks = [result for result in results.values() if len(result) > 0]
            observations.append((min(Time(r["time_start"]).min() for r in chunks), max(Time(r["time_end"]).max() for r in chunks)))
            gtis.extend(zip(Time(gti["start"]), Time(gti["stop"]), strict=True))
        rows[f"tel {tel_id}"] = (
            _intervals(*zip(*gtis, strict=True)) if gtis else _intervals([], []),
            _intervals(*zip(*observations, strict=True)),
            TEL_COLORS.get(tel_id, "gray"),
        )
    if len(tel_ids) > 1:
        rows["stereo"] = (
            intersect_time_intervals(*(gti for gti, _, _ in rows.values())),
            intersect_time_intervals(*(observation for _, observation, _ in rows.values())),
            "black",
        )
    fig, ax = plt.subplots(figsize=(12, 3 + 1.0 * len(rows)))
    lines = []
    for row, (name, (gti, observation, color)) in enumerate(rows.items()):
        # boxes filling the row, up to the axis and to the next rows
        for start, stop in zip(_datetimes(gti["start"]), _datetimes(gti["stop"]), strict=True):
            ax.fill_between([start, stop], row - 0.5, row + 0.5, color=color, lw=0)
        good, total = _total(gti), _total(observation)
        ratio = good / total if total > 0 else np.nan
        lines.append(f"{name}: GTI {_duration(good)} / observation {_duration(total)} = {ratio:.0%}" if total > 0 else f"{name}: no common observation")
    ax.set_ylim(-0.5, len(rows) - 0.5)
    ax.set_yticks(range(len(rows)), list(rows), fontsize=14)
    ax.tick_params(axis="y", length=0)
    for row in range(1, len(rows)):
        ax.axhline(row - 0.5, color="black", lw=0.8)
    ax.set_title("good time intervals\n" + "\n".join(lines), fontsize=14, loc="left")
    _finish(fig, [ax], pdf)
