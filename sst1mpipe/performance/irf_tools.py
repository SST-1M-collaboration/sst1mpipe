"""
IRFs with the ctapipe IRF tools as in the SST-1M Crab paper (arXiv:2506.01733):

- `Spectra`: the spectra of ctapipe (``ctapipe.irf.Spectra``) and those of the paper, the Crab Nebula
  of MAGIC (log-parabola of Aleksić et al. 2015, ``CRAB_MAGIC_JHEAP2015`` of pyirf, Sec. 5.1, 5.3) and
  the protons weighted to protons + helium (DAMPE, ``DAMPE_P_HE_SPECTRUM``), registered in
  ``ctapipe.irf.SPECTRA``: the target spectra of the sst1mpipe IRF tools
- `GlobalThetaPercentileCuts`: the cuts of the paper (Sec. 5.3), a gammaness cut keeping a fraction of
  the gammas in each reconstructed energy bin and one theta cut for all the energies, keeping a
  fraction of the gammas left by the gammaness cut

"""
import operator
from enum import StrEnum

import astropy.units as u
import numpy as np
from ctapipe.irf import spectra
from ctapipe.irf.optimize import PercentileCuts
from pyirf.cuts import evaluate_binned_cut
from pyirf.spectral import CRAB_MAGIC_JHEAP2015, DAMPE_P_He_SPECTRUM

__all__ = [
    "GlobalThetaPercentileCuts",
    "Spectra",
]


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


class GlobalThetaPercentileCuts(PercentileCuts):
    """
    Cuts of the SST-1M Crab paper: gammaness cut keeping ``GhPercentileCutCalculator.target_percentile`` %
    of the gammas in each reconstructed energy bin (as ``PercentileCuts``), and one theta cut for all the
    energies (the same value in every bin), keeping ``ThetaPercentileCutCalculator.target_percentile`` %
    of the gammas left by the gammaness cut in the energy range of the bins (events not weighted, as
    the cuts per bin), within ``theta_min_angle`` and ``theta_max_angle`` (``theta_fill_value`` with
    fewer than ``min_counts`` events)
    """

    def __call__(self, events, quality_query, clf_prefix):
        result = super().__call__(events, quality_query, clf_prefix)
        signal = events["signal"]
        gh_mask = evaluate_binned_cut(
            values=signal["gh_score"], bin_values=signal["reco_energy"], cut_table=result.gh_cuts, op=operator.ge,
        )
        energy = signal["reco_energy"]
        in_range = (energy >= self.reco_energy_bins[0]) & (energy < self.reco_energy_bins[-1])
        theta = signal["theta"][gh_mask & in_range].to(u.deg)
        calculator = self.theta_cut_calculator
        if len(theta) < calculator.min_counts:
            cut = calculator.theta_fill_value.to(u.deg)
        else:
            cut = np.percentile(theta, calculator.target_percentile)
            if calculator.theta_min_angle is not None:
                cut = max(cut, calculator.theta_min_angle.to(u.deg))
            if calculator.theta_max_angle is not None:
                cut = min(cut, calculator.theta_max_angle.to(u.deg))
        table = result.spatial_selection_table
        table["cut"] = u.Quantity(np.full(len(table), cut.to_value(u.deg)), u.deg).to(table["cut"].unit)
        self.log.info("theta cut for all the energies: %.3f deg (%d %%)", cut.to_value(u.deg),
                      calculator.target_percentile)
        return result
