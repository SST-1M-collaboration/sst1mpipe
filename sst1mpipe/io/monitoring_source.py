"""
Monitoring source of the monitoring files of sst1mpipe-monitoring, used by sst1mpipe-process
(``--monitoring-source SST1MMonitoringSource --SST1MMonitoringSource.input_files=<file>``).
"""
import astropy.units as u
from astropy.time import Time
import numpy as np
import tables
from ctapipe.containers import CameraCalibrationContainer, StatisticsContainer, TelescopePointingContainer
from ctapipe.io import HDF5MonitoringSource, read_table
from ctapipe.io.hdf5dataformat import DL1_CAMERA_COEFFICIENTS_GROUP
from ctapipe.io.monitoringtypes import TelescopeMonitoringType
from ctapipe.monitoring import StatisticsInterpolator

from sst1mpipe.io.io import R0_PIXEL_STATISTICS_GROUP
from sst1mpipe.monitoring import last_chunk_index

__all__ = [
    "LastChunkCoefficients",
    "LastChunkStatisticsInterpolator",
    "SST1MMonitoringSource",
    "statistics_container",
    "waveform_statistics_interpolator",
]


class LastChunkStatisticsInterpolator(StatisticsInterpolator):
    """
    Statistics of the last chunk of pedestal events ended at or before the requested time
    (`~sst1mpipe.monitoring.last_chunk_index`): with rolling chunks, the statistics of the last
    ``chunk_size`` pedestal events before the event. The ctapipe `~ctapipe.monitoring.ChunkInterpolator`
    takes instead the last chunk started before the time, which contains the pedestal events
    after it. The times before the end of the first chunk use the first chunk. Out of the time
    range of the chunks (within ``timestamp_tolerance``), the statistics are NaN.
    """

    def add_table(self, tel_id, input_table):
        """As the ctapipe ChunkInterpolator, but the start and end of the chunks are kept as astropy times"""
        super().add_table(tel_id, input_table)
        table = input_table.copy()
        table.sort("time_start")
        self.time_start[tel_id] = Time(table["time_start"])
        self.time_end[tel_id] = Time(table["time_end"])

    def _interpolate_chunk(self, tel_id, column, time, timestamp_tolerance=0 * u.s):
        time_start, time_end = self.time_start[tel_id], self.time_end[tel_id]
        values = self.values[tel_id][column]
        times = time.reshape(-1)
        index = last_chunk_index(time_end, times)
        # astropy times: compared in a common time scale
        in_range = (times >= time_start[0] - timestamp_tolerance) & (times <= time_end.max() + timestamp_tolerance)
        no_value = np.nan if np.isscalar(values[0]) else np.full_like(values[0], np.nan)
        interpolated = [values[i] if ok else no_value for i, ok in zip(index, in_range, strict=True)]
        return interpolated[0] if len(interpolated) == 1 else interpolated


class LastChunkCoefficients:
    """
    Camera calibration coefficients (`~sst1mpipe.monitoring.CameraCoefficientsCalculator`) of the
    last valid chunk of pedestal events ended at or before the requested time, as the statistics
    (`LastChunkStatisticsInterpolator`). ``tables`` by telescope id, with the columns of the ctapipe
    coefficients table and the start and end of the chunks. Out of the time range of the chunks
    (within ``timestamp_tolerance``), or for a telescope without coefficients, the coefficients are
    not filled (``factor`` None).

    The ctapipe HDF5MonitoringSource takes the last coefficients of time before the event, but
    rejects the events before the first chunk.
    """

    def __init__(self, tables):
        self.tables = {}
        for tel_id, table in tables.items():
            table = table.copy()
            table.sort("time_end")
            # time range of all the chunks; only the valid chunks are used
            first, last = Time(table["time_start"]).min(), Time(table["time_end"]).max()
            table = table[np.asarray(table["is_valid"], dtype=bool).reshape(len(table), -1).all(axis=1)]
            self.tables[tel_id] = (table, Time(table["time_end"]), first, last)

    def __call__(self, tel_id, time, timestamp_tolerance=0 * u.s):
        if tel_id not in self.tables:
            return CameraCalibrationContainer()
        table, time_end, first, last = self.tables[tel_id]
        if len(table) == 0 or time < first - timestamp_tolerance or time > last + timestamp_tolerance:
            return CameraCalibrationContainer()
        row = table[last_chunk_index(time_end, time)]
        # the pedestal is subtracted by the R0R1Calibrator: no pedestal offset nor time shift
        return CameraCalibrationContainer(
            time=Time(row["time"]),
            factor=np.asarray(row["factor"]),
            outlier_mask=np.asarray(row["outlier_mask"], dtype=bool),
            is_valid=bool(row["is_valid"]),
        )


class SST1MMonitoringSource(HDF5MonitoringSource):
    """
    Monitoring data of the SST-1M runs (files of sst1mpipe-monitoring), interpolated at the
    time of the events in their monitoring containers (``event.tel[tel_id].monitoring``),
    as by the ctapipe `~ctapipe.io.HDF5MonitoringSource`, with:

    - the statistics of the ADC samples of the pedestal events (R0 tables ``<event type>_waveform``)
      in ``camera.pixel_statistics.pedestal_waveform``
    - the camera calibration coefficients computed from them (voltage drop correction and dead
      pixels, `~sst1mpipe.monitoring.CameraCoefficientsCalculator`) in ``camera.coefficients``,
      applied by the ctapipe CameraCalibrator (`LastChunkCoefficients`)
    - the statistics of the images of the pedestal events of channel 0 in
      ``camera.pixel_statistics.pedestal_image``, of shape (n_pixels,) as the images (DigiCam
      has a single channel), for the NSBImageCleaner

    The statistics at the time of the event are those of the last chunk of pedestal events ended
    before it (`LastChunkStatisticsInterpolator`): with the rolling chunks of sst1mpipe-monitoring,
    the statistics of the last pedestal events. Out of the time range of the chunks, within
    ``timestamp_tolerance``, the statistics are not filled (``std`` is None). The outlier pixels of
    the statistics (e.g. the dead pixels) are NaN.
    Out of the time range of the pointing table, the pointing is NaN.
    """

    def _process_single_file(self, file):
        super()._process_single_file(file)
        self._process_image_statistics()
        self._process_waveform_statistics(file)
        self._process_coefficients(file)

    def _process_image_statistics(self):
        """Statistics of the images of the pedestal events: last chunk ended before the event"""
        for name in list(self._pixel_stats):
            interpolator = LastChunkStatisticsInterpolator()
            for tel_id, tel_statistics in self._pixel_statistics.items():
                if name in tel_statistics:
                    # the outliers are already NaN (HDF5MonitoringSource)
                    interpolator.add_table(tel_id, tel_statistics[name])
            self._pixel_stats[name] = interpolator

    def _process_waveform_statistics(self, file):
        """Statistics of the ADC samples of the pedestal events (R0 pixel statistics tables)"""
        if not hasattr(self, "_waveform_interpolators"):
            self._waveform_interpolators = {}
        with tables.open_file(file) as h5file:
            if R0_PIXEL_STATISTICS_GROUP not in h5file:
                return
            names = [group._v_name for group in h5file.get_node(R0_PIXEL_STATISTICS_GROUP)._f_iter_nodes("Group")]
        for name in names:
            self._waveform_interpolators[name] = waveform_statistics_interpolator({
                tel_id: read_table(file, f"{R0_PIXEL_STATISTICS_GROUP}/{name}/tel_{tel_id:03d}")
                for tel_id in self.subarray.tel_ids
            })

    def _process_coefficients(self, file):
        """
        Camera calibration coefficients of the telescopes: last chunk ended before the event.
        With several files, the coefficients of each telescope are those of the last file which has them.
        """
        if not hasattr(self, "_coefficient_tables"):
            self._coefficient_tables = {}
        with tables.open_file(file) as h5file:
            tel_ids = [
                tel_id for tel_id in self.subarray.tel_ids
                if f"{DL1_CAMERA_COEFFICIENTS_GROUP}/tel_{tel_id:03d}" in h5file
            ]
        for tel_id in tel_ids:
            self._coefficient_tables[tel_id] = read_table(file, f"{DL1_CAMERA_COEFFICIENTS_GROUP}/tel_{tel_id:03d}")
        self._coefficients = None  # built at the first event, once all the files are read

    def fill_monitoring_container(self, event):
        """
        Fill the monitoring containers of the telescopes of the event, at the time of their trigger
        """
        for tel_id, tel_event in event.tel.items():
            if tel_event.dl0 is None:
                raise ValueError(f"Monitoring interpolation requires DL0 trigger information for telescope {tel_id}")
            time = tel_event.dl0.trigger.time
            monitoring = tel_event.monitoring
            statistics = monitoring.camera.pixel_statistics
            for name, tel_statistics in (
                (name, self._pixel_statistics.get(tel_id, {})) for name in self._pixel_stats
            ):
                if name not in tel_statistics:
                    continue
                values = self.get_telescope_values(
                    tel_id, time, TelescopeMonitoringType.PIXEL_STATISTICS, subtype=name,
                )
                field = "pedestal_image" if "pedestal_image" in name else name
                # statistics of channel 0: the images are gain selected
                statistics[field] = statistics_container(values, channel=0)
            if "pedestal_waveform" in statistics.fields:
                for interpolator in getattr(self, "_waveform_interpolators", {}).values():
                    if tel_id in interpolator.values:
                        values = interpolator(tel_id, time, self.timestamp_tolerance)
                        statistics["pedestal_waveform"] = statistics_container(values)
            if self.has_camera_coefficients:
                if self._coefficients is None:
                    self._coefficients = LastChunkCoefficients(self._coefficient_tables)
                monitoring.camera.coefficients = self._coefficients(tel_id, time, self.timestamp_tolerance)
            if tel_id in self._telescope_pointings:
                try:
                    monitoring.pointing = self.get_telescope_pointing_container(tel_id, time)
                except ValueError:
                    # out of the time range of the pointing table
                    monitoring.pointing = TelescopePointingContainer()


def waveform_statistics_interpolator(tables):
    """
    Interpolator of the statistics of the ADC samples of the pedestal events (R0 tables
    ``<event type>_waveform`` of sst1mpipe-monitoring) of the telescopes, ``tables`` by telescope id:
    the last chunk ended before the time (`LastChunkStatisticsInterpolator`), the outliers (e.g. the
    dead pixels) NaN, as in the HDF5MonitoringSource. Used by SST1MMonitoringSource and by
    sst1mpipe-monitoring to calibrate the images of the pedestal events.
    """
    interpolator = LastChunkStatisticsInterpolator()
    for tel_id, table in tables.items():
        table = table.copy()
        for column in ("mean", "median", "std"):
            table[column][table["outlier_mask"].data] = np.nan
        interpolator.add_table(tel_id, table)
    return interpolator


def statistics_container(values, channel=None):
    """
    StatisticsContainer of interpolated statistics (mean, median, std), of a channel if given.
    Not filled (None) if there are no statistics at this time (all NaN).
    """
    if np.all(np.isnan(values["std"])):
        return StatisticsContainer()
    if channel is not None:
        values = {column: values[column][channel] for column in ("mean", "median", "std")}
    return StatisticsContainer(mean=values["mean"], median=values["median"], std=values["std"])
