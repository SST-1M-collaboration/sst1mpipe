"""
Keep only the events of the chosen event types (``EventType`` names, e.g. SKY_PEDESTAL,
DARK_PEDESTAL, SUBARRAY) of an input file, and write them in a ctapipe HDF5 file with the
ctapipe DataWriter (R0 waveforms by default, other levels with the ``DataWriter.write_*`` options).
"""
from ctapipe.containers import EventType
from ctapipe.core import Tool
from ctapipe.core.traits import Bool, Int, List, Path, UseEnum, flag
from ctapipe.io import DataWriter, EventSource
from tqdm import tqdm


class FilterEventsTool(Tool):
    """Write the events of the chosen event types of a file (zfits, simtel, ctapipe HDF5) in HDF5."""

    name = "sst1mpipe-filter-events"
    description = __doc__
    examples = (
        "# sky pedestal events of an observation run\n"
        "sst1mpipe-filter-events -i SST1M1_20260120_1179.fits.fz -o SST1M1_20260120_1179.pedestal.h5 "
        "--event-type SKY_PEDESTAL\n"
        "# pedestal events of a dark run\n"
        "sst1mpipe-filter-events -i SST1M2_20260119_0007.fits.fz -o SST1M2_20260119_0007.dark.h5 "
        "--event-type DARK_PEDESTAL\n"
        "# several types\n"
        "sst1mpipe-filter-events -i run.fits.fz -o run.h5 --event-type SKY_PEDESTAL --event-type SUBARRAY"
    )

    input_url = Path(exists=True, directory_ok=False, help="Input file").tag(config=True)
    event_types = List(
        UseEnum(EventType), minlen=1, help="Event types to keep (EventType names, e.g. SKY_PEDESTAL)"
    ).tag(config=True)
    max_events = Int(None, allow_none=True, help="Maximum number of events to read").tag(config=True)
    progress_bar = Bool(False, help="Show a progress bar").tag(config=True)

    aliases = {
        ("i", "input"): "FilterEventsTool.input_url",
        ("o", "output"): "DataWriter.output_path",
        ("t", "event-type"): "FilterEventsTool.event_types",
        ("m", "max-events"): "FilterEventsTool.max_events",
    }
    flags = {
        **flag("progress", "FilterEventsTool.progress_bar", "show a progress bar", "do not show a progress bar"),
        **flag("overwrite", "DataWriter.overwrite", "overwrite the output file", "do not overwrite the output file"),
    }
    classes = [DataWriter]

    def setup(self):
        # the raw waveforms are what is filtered: written unless the user says otherwise
        self.config.DataWriter.setdefault("write_r0_waveforms", True)
        self.event_source = self.enter_context(
            EventSource(input_url=self.input_url, max_events=self.max_events, parent=self))
        self.writer = self.enter_context(DataWriter(event_source=self.event_source, parent=self))
        self.log.info("Saving the events of types: %s", ", ".join(t.name for t in self.event_types))
        self.n_saved = 0

    def start(self):
        for event in tqdm(self.event_source, desc="Filtering", disable=not self.progress_bar):
            if event.trigger.event_type in self.event_types:
                self.writer(event)
                self.n_saved += 1

    def finish(self):
        self.log.info("Saved %d events in %s", self.n_saved, self.writer.output_path)


def main():
    tool = FilterEventsTool()
    tool.run()


if __name__ == "__main__":
    main()
