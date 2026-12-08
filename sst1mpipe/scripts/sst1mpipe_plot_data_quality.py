"""
Plot of the data quality metrics of the runs of a night (tool sst1mpipe-plot-data-quality): the
value of each metric of each chunk as a function of time, the accepted range of the YAML config,
the failed chunks and the good time intervals, from the output files of sst1mpipe-data-quality.

Usage::

    sst1mpipe-plot-data-quality --input-files "/path/to/night/*.quality.h5" --output night.quality.png
"""
from glob import glob

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import tables  # noqa: E402
import yaml  # noqa: E402
from astropy.time import Time  # noqa: E402
from ctapipe.core import Tool, ToolConfigurationError  # noqa: E402
from ctapipe.core.traits import List, Path, Unicode  # noqa: E402
from ctapipe.io import read_table  # noqa: E402

from sst1mpipe.resources import CONFIG_DIR  # noqa: E402

__all__ = ["PlotDataQualityTool", "accepted_range", "main"]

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


class PlotDataQualityTool(Tool):
    """Plot of the data quality metrics of the runs of a night as a function of time"""

    name = "sst1mpipe-plot-data-quality"
    description = __doc__

    input_files = List(
        Unicode(), help="Quality files of sst1mpipe-data-quality (glob patterns allowed)",
    ).tag(config=True)
    quality_config = Path(
        CONFIG_DIR / "sst1mpipe_data_quality_config.yaml", exists=True, directory_ok=False,
        help="YAML config of sst1mpipe-data-quality (metrics and accepted ranges)",
    ).tag(config=True)
    output = Path(directory_ok=False, help="Output figure (png, pdf)").tag(config=True)

    aliases = {"input-files": "PlotDataQualityTool.input_files", "output": "PlotDataQualityTool.output",
               "quality-config": "PlotDataQualityTool.quality_config"}

    def setup(self):
        self.files = sorted({f for pattern in self.input_files for f in glob(str(pattern))})
        if not self.files or self.output is None:
            raise ToolConfigurationError("Quality files (--input-files) and an output figure (--output) are required")
        self.metrics = [m["Metric"] for m in yaml.safe_load(self.quality_config.read_text())["MetricEvaluator"]["metrics"]]

    def start(self):
        fig, axes = plt.subplots(len(self.metrics), 1, figsize=(12, 2.1 * len(self.metrics)), sharex=True, squeeze=False)
        labels = set()
        for path in self.files:
            with tables.open_file(path) as h5file:
                tel_ids = [int(node._v_name[4:]) for node in h5file.get_node(f"{QUALITY_GROUP}/gti")]
            for tel_id in tel_ids:
                color = TEL_COLORS.get(tel_id, "gray")
                label = f"tel {tel_id}" if tel_id not in labels else None
                labels.add(tel_id)
                gti = read_table(path, f"{QUALITY_GROUP}/gti/tel_{tel_id:03d}")
                for ax, metric in zip(axes[:, 0], self.metrics, strict=True):
                    for start, stop in zip(_datetimes(gti["start"]), _datetimes(gti["stop"]), strict=True):
                        ax.axvspan(start, stop, color=color, alpha=0.08, lw=0)
                    result = read_table(path, f"{QUALITY_GROUP}/{metric['name']}/tel_{tel_id:03d}")
                    start, stop = _datetimes(result["time_start"]), _datetimes(result["time_end"])
                    value = np.asarray(result[metric["descriptor_column"]], dtype=float)
                    failed = ~np.asarray(result["overall_pass"], dtype=bool)
                    ax.hlines(value, start, stop, color=color, lw=2, label=label)
                    ax.plot(start[failed], value[failed], "x", color="red", ms=6)
        for ax, metric in zip(axes[:, 0], self.metrics, strict=True):
            low, high = accepted_range(metric)
            ax.axhspan(low if np.isfinite(low) else ax.get_ylim()[0], high if np.isfinite(high) else ax.get_ylim()[1],
                       color="green", alpha=0.12, lw=0)
            ax.set_title(f"{metric['name']} ({metric['table_column']}): accepted [{low:g}, {high:g}]", fontsize=9, loc="left")
            ax.set_ylabel(metric["descriptor_column"], fontsize=8)
        axes[0, 0].legend(fontsize=8, loc="upper right")
        axes[-1, 0].xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
        axes[-1, 0].set_xlabel("time (UTC). Green band: accepted range, red x: failed chunk, shading: good time intervals")
        fig.tight_layout()
        fig.savefig(self.output, dpi=110)
        self.log.info("Data quality of %d files plotted in %s", len(self.files), self.output)


def main():
    PlotDataQualityTool().run()


if __name__ == "__main__":
    main()
