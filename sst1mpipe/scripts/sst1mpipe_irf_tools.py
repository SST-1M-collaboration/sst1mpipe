"""
``sst1mpipe-optimize-event-selection`` and ``sst1mpipe-compute-irf``: ``ctapipe-optimize-event-selection``
and ``ctapipe-compute-irf`` with the spectra and cuts of the SST-1M Crab paper (`sst1mpipe.performance.irf_tools`):

- the target spectra of the SST-1M Crab paper, ``CRAB_MAGIC_JHEAP2015`` (gammas) and
  ``DAMPE_P_HE_SPECTRUM`` (protons) by default (`sst1mpipe.irf.spectra.Spectra`)
- the cut algorithm ``GlobalThetaPercentileCuts`` (``sst1mpipe_irf_paper_cuts.yaml``)

The other options and configurations are those of the ctapipe tools::

    sst1mpipe-optimize-event-selection --config sst1mpipe_optimize_cuts.yaml --config sst1mpipe_irf_paper_cuts.yaml \\
        -g gamma_point.dl2.h5 -p proton_test.dl2.h5 -o cuts.fits
    sst1mpipe-compute-irf --config sst1mpipe_compute_irf.yaml --cuts cuts.fits --gamma-file gamma_point.dl2.h5 \\
        --proton-file proton_test.dl2.h5 --do-background --spatial-selection-applied -o irf.fits.gz
"""
from ctapipe.core.traits import UseEnum
from ctapipe.tools.compute_irf import IrfTool
from ctapipe.tools.optimize_event_selection import EventSelectionOptimizer

from sst1mpipe.irf.spectra import Spectra
from sst1mpipe.performance.irf_tools import GlobalThetaPercentileCuts

__all__ = ["SST1MEventSelectionOptimizer", "SST1MIrfTool", "GlobalThetaPercentileCuts"]


class SST1MEventSelectionOptimizer(EventSelectionOptimizer):
    """ctapipe-optimize-event-selection with the spectra and cuts of the SST-1M Crab paper"""

    name = "sst1mpipe-optimize-event-selection"
    gamma_target_spectrum = UseEnum(
        Spectra, default_value=Spectra.CRAB_MAGIC_JHEAP2015, help="Spectrum of the weights of the gammas",
    ).tag(config=True)
    proton_target_spectrum = UseEnum(
        Spectra, default_value=Spectra.DAMPE_P_HE_SPECTRUM, help="Spectrum of the weights of the protons",
    ).tag(config=True)


class SST1MIrfTool(IrfTool):
    """ctapipe-compute-irf with the spectra of the SST-1M Crab paper"""

    name = "sst1mpipe-compute-irf"
    gamma_target_spectrum = UseEnum(
        Spectra, default_value=Spectra.CRAB_MAGIC_JHEAP2015, help="Spectrum of the weights of the gammas",
    ).tag(config=True)
    proton_target_spectrum = UseEnum(
        Spectra, default_value=Spectra.DAMPE_P_HE_SPECTRUM, help="Spectrum of the weights of the protons",
    ).tag(config=True)


def optimize_main():
    SST1MEventSelectionOptimizer().run()


def compute_irf_main():
    SST1MIrfTool().run()
