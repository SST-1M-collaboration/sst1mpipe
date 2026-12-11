"""IRFs, as ``ctapipe.irf``"""
from .benchmarks import MinimumStatisticsSensitivity2dMaker
from .optimize import FixedThetaCuts, GlobalThetaPercentileCuts
from .spectra import Spectra

__all__ = ["FixedThetaCuts", "GlobalThetaPercentileCuts", "MinimumStatisticsSensitivity2dMaker", "Spectra"]
