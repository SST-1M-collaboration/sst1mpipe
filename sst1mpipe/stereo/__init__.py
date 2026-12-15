"""
Stereo events of the SST-1M telescopes: combination of the coincident events of the telescopes
(`sst1mpipe.stereo.combiner`) and stereo direction of the disp reconstructor from the disp signs of
the telescopes (`sst1mpipe.stereo.direction`). Importing this package makes the direction combiners
available to the ctapipe reconstructors.
"""
from .combiner import (
    SlidingWindowCombiner,
    StereoEventCombiner,
    SWATEventIdCombiner,
    WhiteRabbitClosestCombiner,
    nearest_index,
)
from .direction import (
    StereoDispSignClosestCombiner,
    StereoDispSignCombiner,
    StereoDispSignCrossingCombiner,
    choose_axes_crossing_disp_signs,
    choose_closest_disp_signs,
    compute_source_position,
)

__all__ = [
    "SlidingWindowCombiner",
    "StereoEventCombiner",
    "SWATEventIdCombiner",
    "WhiteRabbitClosestCombiner",
    "nearest_index",
    "StereoDispSignCombiner",
    "StereoDispSignClosestCombiner",
    "StereoDispSignCrossingCombiner",
    "choose_closest_disp_signs",
    "choose_axes_crossing_disp_signs",
    "compute_source_position",
]
