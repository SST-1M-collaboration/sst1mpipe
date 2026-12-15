"""
Target spectra of the sst1mpipe IRF tools, as ``ctapipe.irf.spectra``: the spectra of ctapipe and those
of the SST-1M Crab paper (arXiv:2506.01733, Sec. 5.1, 5.3), the Crab Nebula of MAGIC (log-parabola of
Aleksić et al. 2015, ``CRAB_MAGIC_JHEAP2015`` of pyirf) and the protons weighted to protons + helium
(DAMPE, ``DAMPE_P_HE_SPECTRUM``), registered in ``ctapipe.irf.SPECTRA``
"""
from enum import StrEnum

from ctapipe.irf import spectra
from pyirf.spectral import CRAB_MAGIC_JHEAP2015, DAMPE_P_He_SPECTRUM

__all__ = ["Spectra"]


class Spectra(StrEnum):
    """Target spectra of the sst1mpipe IRF tools: those of ctapipe and those of the SST-1M Crab paper"""

    CRAB_HEGRA = "CRAB_HEGRA"
    IRFDOC_ELECTRON_SPECTRUM = "IRFDOC_ELECTRON_SPECTRUM"
    IRFDOC_PROTON_SPECTRUM = "IRFDOC_PROTON_SPECTRUM"
    CRAB_MAGIC_JHEAP2015 = "CRAB_MAGIC_JHEAP2015"
    DAMPE_P_HE_SPECTRUM = "DAMPE_P_HE_SPECTRUM"


# ctapipe looks the spectra up by name in SPECTRA (StrEnum members hash as their names)
spectra.SPECTRA[Spectra.CRAB_MAGIC_JHEAP2015] = CRAB_MAGIC_JHEAP2015
spectra.SPECTRA[Spectra.DAMPE_P_HE_SPECTRUM] = DAMPE_P_He_SPECTRUM
