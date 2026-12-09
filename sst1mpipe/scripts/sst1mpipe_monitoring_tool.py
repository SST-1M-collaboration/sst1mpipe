"""
Monitoring data of a SST-1M run, used afterwards by sst1mpipe-process (monitoring source).

The raw data of the run (R0, SST1MEventSource) are read twice:

1. pointing and statistics of the ADC samples of the pedestal events, from which the camera
   calibration coefficients are computed (CameraCoefficientsCalculator: voltage drop correction,
   dead pixels);
2. statistics of the images of the pedestal events, calibrated exactly as the events by
   sst1mpipe-process: R0R1Calibrator, CameraCalibrator with the coefficients of the first pass at
   the time of the pedestal event, and ImageSaturationCorrector.

Content of the monitoring file:

- pointing of the telescopes: altitude and azimuth of the target of the run (TARGET field of
  the file, or SST1MEventSource.pointing_ra/pointing_dec) every pointing_update_interval
  from the first to the last event of the telescope, in the table
  dl0/monitoring/telescope/pointing/tel_XXX (read by the ctapipe PointingInterpolator)
- statistics of the ADC samples of the pedestal events (WaveformStatisticsCalculator), in rolling
  chunks of pedestal events (a chunk of the last chunk_size pedestal events every chunk_shift):
  mean and median of the baseline, std (noise) of the samples and NSB rate (MHz, voltage drop
  model, from the std), in the table
  r0/monitoring/telescope/calibration/camera/pixel_statistics/<event type>_waveform/tel_XXX
- rates of the events in chunks of event_rate_chunk_duration (compute_event_rates): live fraction
  from the camera event numbers, rate of the cosmic events per live time and of each trigger patch, in the table
  r0/monitoring/telescope/event_rate/tel_XXX
- cleaning of the pedestal images as in sst1mpipe-process (ImageProcessor cleaner, with the std of
  the pedestal images), in chunks of pedestal_cleaning_chunk_size pedestal events: fraction of the
  pedestal events surviving the cleaning and of the pixels with a raised picture threshold
  (NSBImageCleaner), in the table dl1/monitoring/telescope/pedestal_cleaning/tel_XXX
- camera calibration coefficients (CameraCoefficientsCalculator), one row per chunk of the
  statistics of the ADC samples of the pedestal events of the run: factor (1 / charge drop due to
  the voltage drop) and outlier_mask (dead pixels), in the ctapipe table
  dl1/monitoring/telescope/calibration/camera/coefficients/tel_XXX
- statistics of the images of the pedestal events (ImageStatisticsCalculator), calibrated as by
  sst1mpipe-process, in rolling chunks of pedestal events, in the ctapipe pixel statistics table
  dl1/monitoring/telescope/calibration/camera/pixel_statistics/<event type>_image/tel_XXX

The event type of the pedestal events is sky_pedestal, dark_pedestal (dark runs) or
electronic_pedestal (bias runs). The statistics are computed as in the
ctapipe-calculate-pixel-statistics tool (aggregation in chunks, outlier detection, validity of
the chunks), and the file is read by the ctapipe HDF5MonitoringSource.
"""
from collections import defaultdict

import astropy.units as u
import numpy as np
from astropy.coordinates import AltAz, get_body
from astropy.table import QTable, Table
from astropy.time import Time
from ctapipe.calib import CameraCalibrator
from ctapipe.containers import CameraMonitoringContainer
from ctapipe.image import ImageProcessor
from ctapipe.image.cleaning import NSBImageCleaner
from ctapipe.core import Provenance, Tool, ToolConfigurationError
from ctapipe.core.traits import Bool, Float, Int, Path, classes_with_traits, flag
from ctapipe.io import EventSource, HDF5TableWriter, metadata, write_table
import ctao_datamodel.models.dataproducts as dp
from ctapipe.io.datawriter import DATA_MODEL_VERSION
from ctapipe.io.hdf5dataformat import DL0_TEL_POINTING_GROUP, DL1_CAMERA_COEFFICIENTS_GROUP, DL1_PIXEL_STATISTICS_GROUP
from ctapipe.monitoring.aggregator import BaseChunking, StatisticsAggregator
from ctapipe.monitoring.outlier import OutlierDetector
from tqdm import tqdm

from sst1mpipe.calib import ImageSaturationCorrector, R0R1Calibrator
from sst1mpipe.io import DL1_PEDESTAL_CLEANING_GROUP, R0_EVENT_RATE_GROUP, R0_PIXEL_STATISTICS_GROUP
from sst1mpipe.io.containers import PEDESTAL_EVENT_TYPES
from sst1mpipe.io.monitoring_source import LastChunkCoefficients
from sst1mpipe.io.sst1m_event_source import SST1MEventSource, triggered_patches
from sst1mpipe.monitoring import (
    CameraCoefficientsCalculator,
    ImageStatisticsCalculator,
    WaveformStatisticsCalculator,
    check_chunk_shift,
    last_chunk_index,
    compute_event_rates,
    compute_pedestal_statistics,
    compute_pixel_statistics,
)
from sst1mpipe.utils.nsb_tools import SiPMVoltageDropModel


class MonitoringTool(Tool):
    """
    Monitoring data of a SST-1M run (raw data): pointing of the telescopes and statistics of
    the ADC samples and of the images of the pedestal events, in chunks of pedestal events
    """

    name = "sst1mpipe-monitoring"
    description = __doc__
    examples = (
        "sst1mpipe-monitoring -i SST1M1_20260120_1179.fits.fz -o SST1M1_20260120_1179.monitoring.h5"
        " --config sst1mpipe/resources/config/sst1mpipe_monitoring_config.json"
    )

    output_path = Path(
        default_value=None,
        allow_none=True,
        directory_ok=False,
        help="Output monitoring file (HDF5)",
    ).tag(config=True)

    overwrite = Bool(default_value=False, help="Overwrite the output file if it exists").tag(config=True)

    progress_bar = Bool(default_value=False, help="Show a progress bar during the event loop").tag(config=True)

    event_rate_chunk_duration = Float(
        default_value=10.0,
        min=1e-3,
        help="Duration of the chunks of the event rates (s)",
    ).tag(config=True)

    pedestal_cleaning_chunk_size = Int(
        default_value=100,
        min=1,
        help="Number of pedestal events of the chunks of the statistics of the cleaning of the pedestal events",
    ).tag(config=True)

    pointing_update_interval = Float(
        default_value=1.0,
        min=1e-3,
        help="Time between two rows of the pointing table of a telescope (s)",
    ).tag(config=True)

    aliases = {
        ("i", "input"): "EventSource.input_url",
        ("o", "output"): "MonitoringTool.output_path",
        ("t", "allowed-tels"): "EventSource.allowed_tels",
        ("m", "max-events"): "EventSource.max_events",
    }

    flags = {
        **flag(
            "overwrite",
            "MonitoringTool.overwrite",
            "overwrite the output file",
            "do not overwrite the output file",
        ),
        **flag(
            "progress",
            "MonitoringTool.progress_bar",
            "show a progress bar during the event loop",
            "do not show a progress bar during the event loop",
        ),
    }

    classes = (
        [
            R0R1Calibrator, CameraCoefficientsCalculator, SiPMVoltageDropModel, CameraCalibrator,
            ImageSaturationCorrector, WaveformStatisticsCalculator, ImageStatisticsCalculator,
        ]
        + classes_with_traits(ImageProcessor)
        + classes_with_traits(EventSource)
        + classes_with_traits(StatisticsAggregator)
        + classes_with_traits(BaseChunking)
        + classes_with_traits(OutlierDetector)
    )

    def setup(self):
        if self.output_path is None:
            raise ToolConfigurationError("The output file is required (-o/--output or MonitoringTool.output_path)")
        if self.output_path.exists() and not self.overwrite:
            raise ToolConfigurationError(f"Output file {self.output_path} exists, use --overwrite to overwrite it")

        self.event_source = self.enter_context(EventSource(parent=self))
        if not isinstance(self.event_source, SST1MEventSource):
            raise ToolConfigurationError(
                f"{self.name} needs the SST-1M raw data (SST1MEventSource), not {type(self.event_source).__name__}"
            )
        subarray = self.event_source.subarray
        self.r0_r1_calibrator = R0R1Calibrator(parent=self, subarray=subarray)
        self.coefficients_calculator = CameraCoefficientsCalculator(parent=self, subarray=subarray)
        self.camera_calibrator = CameraCalibrator(parent=self, subarray=subarray)
        self.image_saturation_corrector = ImageSaturationCorrector(parent=self, subarray=subarray)
        self.waveform_calculator = WaveformStatisticsCalculator(parent=self, subarray=subarray)
        self.image_calculator = ImageStatisticsCalculator(parent=self, subarray=subarray)
        # cleaning of the pedestal images, configured as in sst1mpipe-process (ImageProcessor)
        self.image_processor = ImageProcessor(parent=self, subarray=subarray)
        for calculator in (self.waveform_calculator, self.image_calculator):
            try:
                check_chunk_shift(calculator)
            except ValueError as error:
                raise ToolConfigurationError(str(error)) from error

        # time of the first and last event of each telescope
        self.event_times = {}
        # time (jd1, jd2: no time conversion per event), camera event number and cosmic (not pedestal)
        # of the events of each telescope
        self.event_numbers = defaultdict(list)
        # quantities of the pedestal events of each (telescope, event type), in the event loops
        self.pedestal_waveforms = defaultdict(list)
        self.pedestal_images = defaultdict(list)
        self.pedestal_peak_times = defaultdict(list)
        self.pedestal_cleaning = {}
        # statistics and camera calibration coefficients of each (telescope, event type)
        self.waveform_statistics = {}
        self.image_statistics = {}
        self.coefficients = {}
        # pedestal events without coefficients, whose image is not used
        self.n_pedestals_without_statistics = 0

    def start(self):
        # first pass: times of the events and ADC samples of the pedestal events
        for event in self.with_progress_bar(self.event_source, "pass 1/2"):
            for tel_id in event.dl0.trigger.tels_with_trigger:
                time = event.tel[tel_id].dl0.trigger.time
                first, _ = self.event_times.get(tel_id, (time, time))
                self.event_times[tel_id] = (first, time)
                self.event_numbers[tel_id].append((
                    time.jd1, time.jd2, event.tel[tel_id].r0.camera_event_number,
                    event.dl0.trigger.event_type not in PEDESTAL_EVENT_TYPES,
                    triggered_patches(event.tel[tel_id].r0),
                ))
            if event.dl0.trigger.event_type in PEDESTAL_EVENT_TYPES:
                self.add_pedestal_waveforms(event, event.dl0.trigger.event_type)
        self.waveform_statistics = self.compute_statistics(self.pedestal_waveforms, self.waveform_calculator, "waveform")
        model = self.coefficients_calculator.voltage_drop_model
        for (tel_id, _), table in self.waveform_statistics.items():
            # NSB rate of the pixels from the std of the ADC samples (limited to the range of the model)
            low, high = model.variance_range(tel_id)
            variance = np.clip(np.asarray(table["std"], dtype=np.float64) ** 2, low, high)
            table["nsb_rate"] = model.nsb_rate(tel_id, variance).astype(np.float32)
        if len(self.waveform_statistics) == 0:
            return
        self.coefficients = {
            key: self.coefficients_calculator(statistics, key[0]) for key, statistics in self.waveform_statistics.items()
        }

        # second pass: images of the pedestal events, calibrated with the coefficients of the
        # first pass, as the events by sst1mpipe-process
        coefficients = {
            event_type: LastChunkCoefficients({
                tel_id: table for (tel_id, table_type), table in self.coefficients.items() if table_type == event_type
            })
            for event_type in {event_type for _, event_type in self.coefficients}
        }
        source = self.enter_context(EventSource(parent=self))
        for event in self.with_progress_bar(source, "pass 2/2"):
            event_type = event.dl0.trigger.event_type
            if event_type in coefficients:
                self.add_pedestal_images(event, event_type, coefficients[event_type])
        if self.n_pedestals_without_statistics > 0:
            self.log.warning(
                "%d pedestal events without statistics of the ADC samples: not used for the statistics of the images",
                self.n_pedestals_without_statistics,
            )
        self.image_statistics = self.compute_statistics(self.pedestal_images, self.image_calculator, "image")
        event_type = self.event_source.pedestal_event_type
        for (tel_id, table_type), statistics in self.image_statistics.items():
            if table_type == event_type:
                self.pedestal_cleaning[tel_id] = self.clean_pedestal_images(tel_id, event_type, statistics)

    def with_progress_bar(self, source, description):
        """Events of the event source, with a progress bar"""
        return tqdm(
            source,
            desc=f"{source.__class__.__name__} ({description})",
            total=source.max_events,
            disable=not self.progress_bar,
        )

    def add_pedestal_waveforms(self, event, event_type):
        """Mean and std of the ADC samples of each pixel (R0) of a pedestal event"""
        for tel_id, tel_event in event.tel.items():
            r0 = tel_event.r0
            if r0 is None:
                continue
            samples = np.asarray(r0.waveform, dtype=np.float64)
            moments = np.stack([samples.mean(axis=-1), samples.std(axis=-1)]).astype(np.float32)
            self.pedestal_waveforms[tel_id, event_type].append(
                (event.tel[tel_id].dl0.trigger.time, event.index.event_id, moments)
            )

    def add_pedestal_images(self, event, event_type, coefficients):
        """
        Calibrated image (DL1) of a pedestal event, as the events by sst1mpipe-process:
        R0R1Calibrator, CameraCalibrator with the coefficients at the time of the event (last chunk
        ended before it: voltage drop correction, dead pixels) and ImageSaturationCorrector.
        The events without coefficients are not used, as in sst1mpipe-process.
        """
        for tel_id in event.tel:
            event.tel[tel_id].monitoring.camera.coefficients = coefficients(tel_id, event.dl0.trigger.time)
            if event.tel[tel_id].monitoring.camera.coefficients.factor is None:
                self.n_pedestals_without_statistics += 1
                return
        self.r0_r1_calibrator(event)
        self.camera_calibrator(event)
        self.image_saturation_corrector(event)
        for tel_id, tel_event in event.tel.items():
            dl1 = tel_event.dl1
            if dl1 is None:
                continue
            # shape (n_channels, n_pixels) of the ctapipe pixel statistics
            image = np.asarray(dl1.image, dtype=np.float32)[np.newaxis]
            self.pedestal_images[tel_id, event_type].append((event.tel[tel_id].dl0.trigger.time, event.index.event_id, image))
            self.pedestal_peak_times[tel_id, event_type].append(dl1.peak_time)

    def clean_pedestal_images(self, tel_id, event_type, statistics):
        """
        Cleaning of the pedestal images of the telescope as in sst1mpipe-process (ImageProcessor
        cleaner, with the std of the pedestal images of the last chunk ended before the event), in
        chunks of pedestal_cleaning_chunk_size events (`~sst1mpipe.monitoring.compute_pedestal_statistics`)
        """
        cleaner = self.image_processor.clean
        rows = self.pedestal_images[tel_id, event_type]
        times = Time([time for time, _, _ in rows])
        # the chunks follow the event order: their end times are not monotonic if the event times jump
        end = statistics["time_end"]
        order = np.argsort((end - end[0]).to_value(u.s), kind="stable")
        chunks = order[last_chunk_index(end[order], times)]
        survived, raised = [], []
        for (_, _, image), peak_time, chunk in zip(rows, self.pedestal_peak_times[tel_id, event_type], chunks, strict=True):
            monitoring = CameraMonitoringContainer()
            # statistics of channel 0: the images are gain selected
            std = np.asarray(statistics["std"][chunk])[0]
            monitoring.pixel_statistics.pedestal_image.std = std
            survived.append(np.any(cleaner(tel_id, image[0], peak_time, monitoring=monitoring)))
            raised.append(
                np.mean(cleaner.pedestal_factor.tel[tel_id] * std > cleaner.picture_threshold_pe.tel[tel_id])
                if isinstance(cleaner, NSBImageCleaner) else np.nan
            )
        return compute_pedestal_statistics(
            times.unix_tai, [event_id for _, event_id, _ in rows], survived, raised, self.pedestal_cleaning_chunk_size,
        )

    def compute_statistics(self, pedestal_events, calculator, column):
        """
        Statistics of the quantities ``column`` of the pedestal events of each telescope and
        event type, by (telescope id, event type)
        """
        statistics = {}
        for (tel_id, event_type), rows in sorted(pedestal_events.items(), key=lambda item: (item[0][0], item[0][1].value)):
            times, event_ids, values = zip(*rows, strict=True)
            table = Table(dict(time=Time(times), event_id=np.array(event_ids), **{column: np.array(values)}))
            name = f"{event_type.name.lower()}_{column}"
            try:
                statistics[tel_id, event_type] = compute_pixel_statistics(calculator, table, tel_id, column)
            except ValueError as error:
                self.log.warning("No statistics %s of telescope %d (%d events): %s", name, tel_id, len(table), error)
                continue
            self.log.info(
                "Statistics %s of telescope %d: %d pedestal events, %d chunks (%d valid)",
                name, tel_id, len(table), len(statistics[tel_id, event_type]),
                np.count_nonzero(statistics[tel_id, event_type]["is_valid"]),
            )
        return statistics

    def finish(self):
        if len(self.event_times) == 0:
            self.log.warning("No event read, no monitoring data written")
            return
        self.write_configuration()
        self.write_pointing_tables()
        self.write_statistics_tables(self.waveform_statistics, "waveform", R0_PIXEL_STATISTICS_GROUP)
        self.write_statistics_tables(self.image_statistics, "image", DL1_PIXEL_STATISTICS_GROUP)
        self.write_coefficients_tables()
        self.write_event_rate_tables()
        for tel_id, table in self.pedestal_cleaning.items():
            write_table(table, self.output_path, f"{DL1_PEDESTAL_CLEANING_GROUP}/tel_{tel_id:03d}")
            self.log.info(
                "Cleaning of the pedestal events of telescope %d: survival fraction %.3f",
                tel_id, np.mean(table["pedestal_survival_fraction"]),
            )
        Provenance().add_output_file(str(self.output_path), role="Monitoring")
        self.log.info("Monitoring data written in %s", self.output_path)

    def write_configuration(self):
        """
        Description of the telescope of the run, scheduling and observation blocks and reference
        metadata (as in the files of the ctapipe DataWriter)
        """
        source = self.event_source
        subarray = source.subarray
        with HDF5TableWriter(self.output_path, mode="w", add_prefix=True, parent=self) as writer:
            subarray.to_hdf(writer.h5file)
            for scheduling_block in source.scheduling_blocks.values():
                writer.write("configuration/observation/scheduling_block", scheduling_block)
            for observation_block in source.observation_blocks.values():
                writer.write("configuration/observation/observation_block", observation_block)
            obs_ids = source.obs_ids
            product = dp.Product(
                description="SST-1M monitoring data (sst1mpipe-monitoring)",
                creation_time=Time.now(),
                data=dp.ProductType(
                    level=dp.DataLevel.R0,
                    division=dp.DataDivision.MONITORING,
                    association=dp.DataAssociation.TELESCOPE,
                    type=dp.DataType.OBSERVATION,
                ),
                instance=dp.InstanceIdentifier(
                    obs_id=obs_ids[0] if len(obs_ids) == 1 else None,
                    facility_name=dp.FacilityName.CTAO,
                ),
                curation=metadata.Curation(parent=self).to_model(),
                model=dp.DataModel(name="ctapipe", version=DATA_MODEL_VERSION, url=None),
                contact=metadata.Contact(parent=self).to_model(),
            )
            metadata.write_product_metadata_hdf5(product, writer.h5file)

    def write_pointing_tables(self):
        """
        Altitude, azimuth and angular distance to the Moon of the pointing of each telescope, and altitude
        of the Sun, every pointing_update_interval,
        from its first to its last event
        """
        pointing = self.event_source.pointing
        if pointing is None:
            self.log.warning("No pointing for the run (target %r): no pointing table", self.event_source.target)
            return
        subarray = self.event_source.subarray
        locations = subarray.tel_coords.to_earth_location()
        for tel_id, (first, last) in self.event_times.items():
            duration = (last - first).to_value(u.s)
            offsets = np.unique(np.append(np.arange(0, duration, self.pointing_update_interval), duration))
            times = first + offsets * u.s
            location = locations[subarray.tel_index_array[tel_id]]
            altaz = pointing.transform_to(AltAz(obstime=times, location=location))
            moon = get_body("moon", times, location).transform_to(altaz)
            table = QTable(dict(
                time=times, azimuth=altaz.az.to(u.rad), altitude=altaz.alt.to(u.rad),
                moon_separation=altaz.separation(moon).to(u.rad),
                sun_altitude=get_body("sun", times, location).transform_to(altaz).alt.to(u.rad),
            ))
            write_table(table, self.output_path, f"{DL0_TEL_POINTING_GROUP}/tel_{tel_id:03d}")
            self.log.info("Pointing of telescope %d: %d rows", tel_id, len(table))

    def write_coefficients_tables(self):
        """
        Camera calibration coefficients of each telescope, from the pedestal events of the type of
        the run (pedestal_event_type of the event source), in the ctapipe coefficients table
        """
        event_type = self.event_source.pedestal_event_type
        for (tel_id, table_type), table in self.coefficients.items():
            if table_type == event_type:
                write_table(table, self.output_path, f"{DL1_CAMERA_COEFFICIENTS_GROUP}/tel_{tel_id:03d}")
                self.log.info("Camera calibration coefficients of telescope %d: %d chunks", tel_id, len(table))

    def write_event_rate_tables(self):
        """Rates and live fraction of the events of each telescope (`~sst1mpipe.monitoring.compute_event_rates`)"""
        for tel_id, rows in self.event_numbers.items():
            jd1, jd2, number, is_cosmic, patches = zip(*rows, strict=True)
            time = Time(np.array(jd1), np.array(jd2), format="jd", scale=self.event_times[tel_id][0].scale).unix_tai
            # rate per trigger patch only if the trigger outputs are in the data for every event
            patches = None if any(p is None for p in patches) else np.array(patches)
            table = compute_event_rates(
                time, np.array(number), np.array(is_cosmic), self.event_rate_chunk_duration * u.s, patches,
            )
            write_table(table, self.output_path, f"{R0_EVENT_RATE_GROUP}/tel_{tel_id:03d}")
            self.log.info(
                "Event rate of telescope %d: %d chunks, live fraction %.3f",
                tel_id, len(table), np.nanmean(table["live_fraction"]),
            )

    def write_statistics_tables(self, statistics, column, group):
        """Statistics of each telescope and event type, in the tables ``group/<event type>_<column>/tel_XXX``"""
        for (tel_id, event_type), table in statistics.items():
            write_table(table, self.output_path, f"{group}/{event_type.name.lower()}_{column}/tel_{tel_id:03d}")


def main():
    tool = MonitoringTool()
    tool.run()


if __name__ == "__main__":
    main()
