"""
Plots of the data quality metrics of the output files of sst1mpipe-data-quality (tool
sst1mpipe-plot-data-quality), e.g. all the runs of a night of both telescopes, in one PDF file:
the metrics as a function of time with their accepted range (from the YAML config of
sst1mpipe-data-quality), and a last page with the good time intervals of each telescope and their
intersection (stereo).

Usage::

    sst1mpipe-plot-data-quality --output 20250120.quality.pdf quality/*.quality.h5

The input files are given as arguments or with ``--input-files`` (repeated).
"""
import yaml
from ctapipe.core import Tool, ToolConfigurationError
from ctapipe.core.traits import List, Path

from sst1mpipe.quality import plot_quality
from sst1mpipe.resources import CONFIG_DIR

__all__ = ["PlotDataQualityTool", "main"]


class PlotDataQualityTool(Tool):
    """Plots of the data quality metrics of the output files of sst1mpipe-data-quality"""

    name = "sst1mpipe-plot-data-quality"
    description = __doc__

    input_files = List(
        Path(exists=True, directory_ok=False), default_value=[], help="Output files of sst1mpipe-data-quality (also the arguments)",
    ).tag(config=True)
    output = Path(directory_ok=False, help="PDF file of the plots").tag(config=True)
    quality_config = Path(
        CONFIG_DIR / "sst1mpipe_data_quality_config.yaml", exists=True, directory_ok=False,
        help="YAML config of sst1mpipe-data-quality: the metrics plotted and their accepted range",
    ).tag(config=True)

    aliases = {
        ("i", "input-files"): "PlotDataQualityTool.input_files",
        ("o", "output"): "PlotDataQualityTool.output",
        "quality-config": "PlotDataQualityTool.quality_config",
    }

    def setup(self):
        self.input_files = [*self.input_files, *self.extra_args]
        if not self.input_files:
            raise ToolConfigurationError("No input file")

    def start(self):
        metrics = yaml.safe_load(self.quality_config.read_text())["MetricEvaluator"]["metrics"]
        pages = plot_quality(self.input_files, [m["Metric"] for m in metrics], self.output)
        self.log.info("Metrics plotted in %s (%d pages)", self.output, pages)


def main():
    PlotDataQualityTool().run()


if __name__ == "__main__":
    main()
