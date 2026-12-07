"""
Cut optimization of the SST-1M Crab paper (arXiv:2506.01733), as ``ctapipe.irf.optimize``:
`GlobalThetaPercentileCuts`, the cuts of the paper (Sec. 5.3), a gammaness cut keeping a fraction of
the gammas in each reconstructed energy bin and one theta cut for all the energies, keeping a
fraction of the gammas left by the gammaness cut; `FixedThetaCuts`, the same gammaness cut and a fixed
theta cut for all the energies (``theta_cut``, 0.2 deg: the cut of the analysis of the paper with
sst1mpipe < 0.9, ``global_theta_cut``)
"""
import operator

import astropy.units as u
import numpy as np
from ctapipe.core.traits import AstroQuantity
from ctapipe.irf.optimize import PercentileCuts
from pyirf.cuts import evaluate_binned_cut

__all__ = [
    "FixedThetaCuts",
    "GlobalThetaPercentileCuts",
]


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


class FixedThetaCuts(PercentileCuts):
    """
    Gammaness cut keeping ``GhPercentileCutCalculator.target_percentile`` % of the gammas in each
    reconstructed energy bin (as ``PercentileCuts``), and a fixed theta cut ``theta_cut`` for all the
    energies (the analysis of the SST-1M Crab paper with sst1mpipe < 0.9: ``global_theta_cut`` 0.2 deg,
    about 80 % containment). Selected with ``EventSelectionOptimizer.optimization_algorithm:
    FixedThetaCuts`` and ``FixedThetaCuts.theta_cut``.
    """

    theta_cut = AstroQuantity(
        default_value=u.Quantity(0.2, u.deg),
        physical_type=u.physical.angle,
        help="Theta cut for all the energies",
    ).tag(config=True)

    def __call__(self, events, quality_query, clf_prefix):
        result = super().__call__(events, quality_query, clf_prefix)
        table = result.spatial_selection_table
        table["cut"] = u.Quantity(np.full(len(table), self.theta_cut.to_value(u.deg)), u.deg).to(table["cut"].unit)
        self.log.info("theta cut for all the energies: %.3f deg (fixed)", self.theta_cut.to_value(u.deg))
        return result
