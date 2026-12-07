"""
``sst1mpipe-optimize-event-selection``: ``ctapipe-optimize-event-selection`` with the spectra and cuts of the SST-1M Crab paper (`sst1mpipe.performance.irf_tools`):

- ``--crab MAGIC`` (default) or ``HEGRA``: Crab Nebula spectrum of ``CRAB_HEGRA`` in the configurations
- ``--background p_he`` (default, protons weighted to protons + helium) or ``protons``: proton spectrum of
  ``IRFDOC_PROTON_SPECTRUM``
- the cut algorithm ``GlobalThetaPercentileCuts`` (``sst1mpipe_irf_paper_cuts.yaml``)

The other options and configurations are those of the ctapipe tool::

    sst1mpipe-optimize-event-selection --config sst1mpipe_optimize_cuts.yaml --config sst1mpipe_irf_paper_cuts.yaml \\
        -g gamma_point.dl2.h5 -p proton_test.dl2.h5 -o cuts.fits
"""
from ctapipe.core.traits import CaselessStrEnum
from ctapipe.tools.optimize_event_selection import EventSelectionOptimizer

from sst1mpipe.performance.irf_tools import BACKGROUND_SPECTRA, CRAB_SPECTRA, GlobalThetaPercentileCuts, use_spectra

__all__ = ["SST1MEventSelectionOptimizer", "GlobalThetaPercentileCuts"]

def _crab_trait():
    return CaselessStrEnum(
        list(CRAB_SPECTRA), default_value="MAGIC",
        help="Crab Nebula spectrum of CRAB_HEGRA: MAGIC (log-parabola, SST-1M Crab paper) or HEGRA",
    ).tag(config=True)


def _background_trait():
    return CaselessStrEnum(
        list(BACKGROUND_SPECTRA), default_value="p_he",
        help="Proton spectrum of IRFDOC_PROTON_SPECTRUM: p_he (protons + helium of DAMPE) or protons",
    ).tag(config=True)


class SST1MEventSelectionOptimizer(EventSelectionOptimizer):
    """ctapipe-optimize-event-selection with the spectra and cuts of the SST-1M Crab paper"""

    name = "sst1mpipe-optimize-event-selection"
    crab = _crab_trait()
    background = _background_trait()
    aliases = {**EventSelectionOptimizer.aliases, "crab": "SST1MEventSelectionOptimizer.crab",
               "background": "SST1MEventSelectionOptimizer.background"}

    def setup(self):
        use_spectra(crab=self.crab.upper(), background=self.background.lower())
        super().setup()


def optimize_main():
    SST1MEventSelectionOptimizer().run()
