"""
Monitoring of the SST-1M telescopes: statistics of the pedestal events, computed in chunks of
events with the ctapipe monitoring components (`ctapipe.monitoring`), and the camera calibration
coefficients computed from them, see the ``sst1mpipe-monitoring`` tool.
"""
from .coefficients import VOLTAGE_DROP_CORRECTIONS, CameraCoefficientsCalculator
from .event_statistics import compute_event_rates, compute_pedestal_statistics
from .pixel_statistics import (
    ImageStatisticsCalculator,
    PedestalWaveformAggregator,
    WaveformStatisticsCalculator,
    check_chunk_shift,
    compute_pixel_statistics,
    chunk_interpolation,
    interpolate_chunks,
)

__all__ = [
    "CameraCoefficientsCalculator",
    "ImageStatisticsCalculator",
    "PedestalWaveformAggregator",
    "WaveformStatisticsCalculator",
    "check_chunk_shift",
    "compute_event_rates",
    "compute_pedestal_statistics",
    "compute_pixel_statistics",
    "chunk_interpolation",
    "interpolate_chunks",
    "VOLTAGE_DROP_CORRECTIONS",
]
