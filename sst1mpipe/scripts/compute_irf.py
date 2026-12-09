"""
``sst1mpipe-compute-irf``: ``ctapipe-compute-irf`` with the target spectra of the SST-1M Crab paper,
``CRAB_MAGIC_JHEAP2015`` (gammas) and ``DAMPE_P_HE_SPECTRUM`` (protons) by default (`sst1mpipe.irf.spectra.Spectra`),
and the sensitivity ``MinimumStatisticsSensitivity2dMaker`` (``sst1mpipe_compute_irf.yaml``).
The other options and configurations are those of the ctapipe tool::

    sst1mpipe-compute-irf --config sst1mpipe_compute_irf.yaml --cuts cuts.fits --gamma-file gamma_point.dl2.h5 \\
        --proton-file proton_test.dl2.h5 --do-background --spatial-selection-applied -o irf.fits.gz
"""
from ctapipe.core.traits import UseEnum
from ctapipe.tools.compute_irf import IrfTool

from sst1mpipe.irf.benchmarks import MinimumStatisticsSensitivity2dMaker
from sst1mpipe.irf.spectra import Spectra

__all__ = ["SST1MIrfTool", "MinimumStatisticsSensitivity2dMaker"]


class SST1MIrfTool(IrfTool):
    """ctapipe-compute-irf with the spectra of the SST-1M Crab paper"""

    name = "sst1mpipe-compute-irf"
    gamma_target_spectrum = UseEnum(
        Spectra, default_value=Spectra.CRAB_MAGIC_JHEAP2015, help="Spectrum of the weights of the gammas",
    ).tag(config=True)
    proton_target_spectrum = UseEnum(
        Spectra, default_value=Spectra.DAMPE_P_HE_SPECTRUM, help="Spectrum of the weights of the protons",
    ).tag(config=True)


def main():
    SST1MIrfTool().run()
