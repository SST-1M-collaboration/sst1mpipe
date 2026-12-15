"""sst1mpipe-filter-events: keeps only the events of the chosen types"""
from ctapipe.containers import EventType
from ctapipe.core import run_tool
from ctapipe.io import EventSource, read_table
from conftest import DARK_FILE, OBSERVATION_RUNS

from sst1mpipe.scripts.sst1mpipe_filter_events_tool import FilterEventsTool


def filter_events(input_file, output, *event_types):
    argv = [f"--input={input_file}", f"--output={output}", "--max-events=150"]
    assert run_tool(FilterEventsTool(), argv=argv + [f"--event-type={t}" for t in event_types]) == 0
    with EventSource(output) as source:
        return [event.trigger.event_type for event in source]


def test_filter_sky_pedestal(tmp_path):
    output = tmp_path / "run.pedestal.h5"
    types = filter_events(OBSERVATION_RUNS[21]["path"], output, "SKY_PEDESTAL")
    assert types == [EventType.SKY_PEDESTAL] * OBSERVATION_RUNS[21]["n_pedestals"]
    assert len(read_table(output, "/r0/event/telescope/tel_021")) == len(types)  # raw waveforms written


def test_filter_dark_and_combination(tmp_path):
    types = filter_events(DARK_FILE, tmp_path / "run.dark.h5", "DARK_PEDESTAL")
    assert len(types) > 0 and set(types) == {EventType.DARK_PEDESTAL}
    types = filter_events(OBSERVATION_RUNS[21]["path"], tmp_path / "both.h5", "SKY_PEDESTAL", "SUBARRAY")
    assert set(types) == {EventType.SKY_PEDESTAL, EventType.SUBARRAY}
