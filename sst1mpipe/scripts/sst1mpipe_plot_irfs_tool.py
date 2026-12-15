"""
``sst1mpipe-plot-irfs``: plots of the IRFs, benchmarks and cuts of ``sst1mpipe-compute-irf`` and
``sst1mpipe-optimize-event-selection`` and of the gamma/hadron separation of the DL2, one plot per figure
with the same axis limits (`sst1mpipe.visualization.irf`). With several inputs, one series per input (e.g. the
modes tel1, tel2, stereo).

    sst1mpipe-plot-irfs --irf tel1=irf/optimized/tel1/ze20 --dl2 tel1=dl2/ze20/tel1 -o plots/tel1
    sst1mpipe-plot-irfs --irf tel1=irf/optimized/tel1/ze20 --irf stereo=irf/optimized/stereo/ze20 -o plots/comparison

``--reference``: other IRF directories of the same format, drawn as lines, e.g. the published
performance with ``ref:<directory>`` (in `sst1mpipe.io.REFERENCE_DIRECTORY`):
the SST-1M Crab paper (arXiv:2506.01733), ``crab_paper_2025/<mode>/ze<zenith>``: tel1, stereo
at ze30, ze50 (energy bias and resolution, angular resolution, sensitivity), tel1, tel2, stereo
at ze20 (effective area); CTAO prod5, ``ctao_prod5/<north|south>/ze<20|40|60>``; the sensitivity of ``lhaaso_1yr``, ``hawc_1yr``, ``veritas_50h``,
``hess_50h``, ``astri_50h``

    sst1mpipe-plot-irfs --irf stereo=irf/paper/stereo/ze20 \\
        --reference "paper 30°=ref:crab_paper_2025/stereo/ze30" \\
        --reference "paper 20°=ref:crab_paper_2025/stereo/ze20" --reference "ASTRI=ref:astri_50h" -o plots/paper
"""
from pathlib import Path

from ctapipe.core import Tool
from ctapipe.core.traits import List, Path as PathTrait, Unicode

from sst1mpipe.io import REFERENCE_DIRECTORY, read_gammaness, read_irf_directory
from sst1mpipe.visualization.irf import plot_gamma_hadron_separation, plot_irfs

__all__ = ["PlotIRFs"]


def parse_labelled_path(text):
    """``<label>=<directory>`` -> (label, directory); ``ref:<directory>`` in `REFERENCE_DIRECTORY`"""
    label, _, path = text.partition("=")
    if not path:
        raise ValueError(f"expected <label>=<directory>, got {text}")
    if path.startswith("ref:"):
        return label, REFERENCE_DIRECTORY / path.removeprefix("ref:")
    return label, Path(path)


class PlotIRFs(Tool):
    name = "sst1mpipe-plot-irfs"
    description = __doc__

    irf = List(Unicode(), help="<label>=<directory with irf_point_like.fits.gz, benchmarks_point_like.fits.gz, cuts.fits>").tag(config=True)
    dl2 = List(Unicode(), help="<label>=<directory with gamma_point.dl2.h5 and proton_test.dl2.h5> (gammaness, ROC)").tag(config=True)
    reference = List(Unicode(), help="<label>=<IRF directory>, drawn as lines; ref:<directory>: published performance, "
                                    "e.g. ref:crab_paper_2025/tel1/ze30").tag(config=True)
    output_dir = PathTrait(directory_ok=True, file_ok=False, help="Directory of the figures").tag(config=True)
    title = Unicode("", help="title of the legends (the figures have no title), e.g. '30°, optimized cuts'").tag(config=True)

    aliases = {"irf": "PlotIRFs.irf", "dl2": "PlotIRFs.dl2", "reference": "PlotIRFs.reference",
               ("o", "output-dir"): "PlotIRFs.output_dir", "title": "PlotIRFs.title"}

    def setup(self):
        if not self.irf and not self.reference:
            raise ValueError("no --irf nor --reference")
        if self.output_dir is None:
            raise ValueError("no --output-dir")

    def start(self):
        irfs = dict(parse_labelled_path(text) for text in self.irf)
        references = dict(parse_labelled_path(text) for text in self.reference)
        paths = plot_irfs({label: read_irf_directory(path) for label, path in irfs.items()}, self.output_dir,
                          title=self.title,
                          references={label: read_irf_directory(path) for label, path in references.items()})
        if self.dl2:
            inputs = {label: (read_gammaness(path / "gamma_point.dl2.h5"), read_gammaness(path / "proton_test.dl2.h5"))
                      for label, path in map(parse_labelled_path, self.dl2)}
            paths += plot_gamma_hadron_separation(inputs, self.output_dir, title=self.title)
        self.log.info("%d figures in %s", len(paths), self.output_dir)


def main():
    PlotIRFs().run()


if __name__ == "__main__":
    main()
