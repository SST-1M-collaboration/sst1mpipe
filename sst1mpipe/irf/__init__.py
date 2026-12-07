"""IRFs, as ``ctapipe.irf``"""
from .benchmarks import MinimumStatisticsSensitivity2dMaker
from .optimize import GlobalThetaPercentileCuts
from .spectra import Spectra

__all__ = ["GlobalThetaPercentileCuts", "MinimumStatisticsSensitivity2dMaker", "Spectra"]
