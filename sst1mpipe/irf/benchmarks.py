"""
Benchmarks of the SST-1M Crab paper (arXiv:2506.01733), as ``ctapipe.irf.benchmarks``:
`MinimumStatisticsSensitivity2dMaker`, the sensitivity of ctapipe (``Sensitivity2dMaker``) only in the
energy bins with more than ``min_simulated_signal`` simulated gammas in the ON region and more than
``min_simulated_background`` simulated protons in the background region (10, as sst1mpipe < 0.9),
NaN in the other ones
"""
import numpy as np
from astropy.io.fits import BinTableHDU
from astropy.table import QTable
from ctapipe.core.traits import Int
from ctapipe.irf.benchmarks import Sensitivity2dMaker

__all__ = ["MinimumStatisticsSensitivity2dMaker"]


class MinimumStatisticsSensitivity2dMaker(Sensitivity2dMaker):
    """
    ``Sensitivity2dMaker`` of ctapipe (pyirf ``calculate_sensitivity``: 5 sigma, excess of at least 10
    weighted events and 5 % of the background) with the condition of sst1mpipe < 0.9 on the statistics of
    the simulations: the sensitivity of an energy bin (``RELATIVE_SENSITIVITY``, ``FLUX_SENSITIVITY``,
    ``ENERGY_FLUX_SENSITIVITY``, ``SIGNIFICANCE``) is NaN unless more than ``min_simulated_signal``
    simulated gammas are left in the ON region and more than ``min_simulated_background`` simulated
    protons in the background region (the offset bin, see ``fov_offset_*``), after the cuts. These
    numbers of simulated events (not weighted) are written in ``N_SIGNAL_SIMULATED`` and
    ``N_BACKGROUND_SIMULATED`` (``N_SIGNAL`` and ``N_BACKGROUND`` of ctapipe are scaled). Selected with
    ``IrfTool.sensitivity_maker_name: MinimumStatisticsSensitivity2dMaker``; the settings of the
    ``Sensitivity2dMaker`` section apply.
    """

    min_simulated_signal = Int(
        default_value=10, min=0,
        help="Sensitivity of an energy bin only with more than this number of simulated gammas in the ON region",
    ).tag(config=True)

    min_simulated_background = Int(
        default_value=10, min=0,
        help="Sensitivity of an energy bin only with more than this number of simulated protons in the background region",
    ).tag(config=True)

    def __call__(self, signal_events, background_events, spatial_selection_table, gamma_spectrum,
                 extname="SENSITIVITY"):
        from ctapipe.irf.benchmarks import _get_2d_result_table

        hdu = super().__call__(signal_events, background_events, spatial_selection_table, gamma_spectrum, extname)
        table = QTable.read(hdu)
        energy_bins = self.reco_energy_bins
        _, fov_bin_idx, shape = _get_2d_result_table(signal_events, energy_bins, self.fov_offset_bins)
        n_signal, n_background = np.zeros(shape, dtype=np.int64), np.zeros(shape, dtype=np.int64)
        offset = background_events["reco_source_fov_offset"]
        for i in range(len(self.fov_offset_bins) - 1):
            n_signal[i], _ = np.histogram(signal_events["reco_energy"][fov_bin_idx == i], energy_bins)
            in_ring = (offset >= self.fov_offset_bins[i]) & (offset < self.fov_offset_bins[i + 1])
            n_background[i], _ = np.histogram(background_events["reco_energy"][in_ring], energy_bins)
        invalid = (n_signal <= self.min_simulated_signal) | (n_background <= self.min_simulated_background)
        for name in ("SIGNIFICANCE", "RELATIVE_SENSITIVITY", "FLUX_SENSITIVITY", "ENERGY_FLUX_SENSITIVITY"):
            values = table[name].copy()
            values[0][invalid] = np.nan
            table[name] = values
        table["N_SIGNAL_SIMULATED"] = n_signal[np.newaxis]
        table["N_BACKGROUND_SIMULATED"] = n_background[np.newaxis]
        self.log.info(
            "sensitivity: %d / %d energy bins with more than %d simulated gammas and %d simulated protons",
            np.count_nonzero(~invalid), invalid.size, self.min_simulated_signal, self.min_simulated_background,
        )
        header = hdu.header.copy()
        header["MINSIMS"] = (self.min_simulated_signal, "Simulated gammas per bin: more than")
        header["MINSIMB"] = (self.min_simulated_background, "Simulated protons per bin: more than")
        return BinTableHDU(table, header=header, name=extname)
