"""
Event source of the telescope events sent in a ZMQ stream (protocol buffers, e.g. by the
camera server for the real time analysis): DigiCam R0 events (``DataModel.CameraEvent``,
as in the zfits files) and CTAO R1 and DL0 events.
"""
from collections import deque
from dataclasses import dataclass
from functools import partial

import numpy as np
import zmq
from astropy.time import Time
from ctapipe.containers import (
    DL0CameraContainer,
    EventType,
    SubarrayDL0Container,
    TelescopeDL0Container,
    TelescopeEventIndexContainer,
    TelescopeR1Container,
    ObservationBlockContainer,
    SchedulingBlockContainer,
    SchedulingBlockType,
)
from ctapipe.core.traits import Dict, List, Path, Undefined, Unicode, UseEnum
from ctapipe.instrument import SubarrayDescription
from ctapipe.io import EventSource
from ctapipe.io.datalevels import DataLevel
from ctapipe.time import ctao_high_res_to_time
from protozfits import (
    CoreMessages_pb2,
    DL0v1_Telescope_pb2,
    ProtoDataModel_pb2,
    R1v1_pb2,
    any_array_to_numpy,
    make_namedtuple,
)

from sst1mpipe.io.containers import SST1MArrayEventContainer, StreamCameraConfigContainer
from sst1mpipe.io.containers import PEDESTAL_EVENT_TYPES
from sst1mpipe.io.sst1m_event_source import fill_r0_event, parse_swapped_modules, pixel_order
from sst1mpipe.resources import SUBARRAY_FILE

__all__ = ["ZMQEventSource", "DataStream"]

CAMERA_CONFIG_FIELDS = (
    "tel_id", "local_run_id", "config_time_s", "camera_config_id", "num_modules", "num_pixels",
    "num_channels", "num_samples_nominal", "num_samples_long", "num_samples_removed_start",
    "num_samples_removed_end", "data_model_version", "calibration_service_id", "calibration_algorithm_id",
)


@dataclass
class DataStream:
    """Data stream of a telescope: its scheduling and observation blocks and the waveform encoding"""

    tel_id: int
    sb_id: int
    obs_id: int
    waveform_scale: float = 1.0
    waveform_offset: float = 0.0


# transports of the ZMQ endpoints (libzmq)
ZMQ_TRANSPORTS = ("tcp", "ipc", "inproc", "pgm", "epgm", "vmci")


def is_zmq_endpoint(url):
    """
    True if ``url`` is a ZMQ endpoint ``<transport>://<address>``, e.g. ``tcp://192.168.1.1:1986``,
    ``tcp://[2a7d::1]:8000``, ``ipc:///tmp/stream`` or ``inproc://name``. The address of a
    ``tcp`` endpoint ends with a port (or ``*``). Paths and other URLs (``http://``,
    ``file://``) are not endpoints.
    """
    if not isinstance(url, str):
        return False
    transport, separator, address = url.partition("://")
    if separator == "" or transport not in ZMQ_TRANSPORTS or address == "":
        return False
    if transport == "tcp":
        host, colon, port = address.rpartition(":")
        return colon == ":" and host != "" and (port.isdigit() or port == "*")
    return True


def run_header_obs_id(run_header):
    """
    obs_id of a DigiCam run header (``DataModel.CameraRunHeader``): its ``run_id`` if set,
    otherwise the date and the run number as for the files (``<YYYYMMDD><run:04d>``,
    e.g. 202601210206) with the date of ``dateMJD``, or the run number without date.
    """
    if run_header.run_id:
        return int(run_header.run_id)
    if run_header.dateMJD:
        date = Time(run_header.dateMJD, format="mjd", scale="utc").strftime("%Y%m%d")
        return int(f"{date}{run_header.runNumber:04d}")
    return int(run_header.runNumber)


# message type of the stream -> protobuf message class and field(s) of the telescope id
_TEL_ID_FIELDS = {
    CoreMessages_pb2.CAMERA_EVENT: (ProtoDataModel_pb2.CameraEvent, ("telescopeID", )),
    CoreMessages_pb2.CAMERA_RUN_HEADER: (ProtoDataModel_pb2.CameraRunHeader, ("telescopeID", "telescope_id")),
    CoreMessages_pb2.R1_EVENT: (R1v1_pb2.Event, ("tel_id", )),
    CoreMessages_pb2.TELESCOPE_DATA_STREAM: (R1v1_pb2.TelescopeDataStream, ("tel_id", )),
    CoreMessages_pb2.CAMERA_CONFIG: (R1v1_pb2.CameraConfiguration, ("tel_id", )),
    CoreMessages_pb2.DL0_TELESCOPE_EVENT: (DL0v1_Telescope_pb2.Event, ("tel_id", )),
    CoreMessages_pb2.DL0_TELESCOPE_DATA_STREAM: (DL0v1_Telescope_pb2.DataStream, ("tel_id", )),
    CoreMessages_pb2.DL0_TELESCOPE_CAMERA_CONFIG: (DL0v1_Telescope_pb2.CameraConfiguration, ("tel_id", )),
}


def message_tel_id(msg_type, payload):
    """Telescope id of a payload of a message of the stream, None if it has none"""
    if msg_type not in _TEL_ID_FIELDS:
        return None
    message_class, fields = _TEL_ID_FIELDS[msg_type]
    message = message_class()
    message.ParseFromString(payload)
    for field in fields:
        tel_id = getattr(message, field)
        if tel_id:
            return int(tel_id)
    return None


def stream_event_type(value, pedestal_type=EventType.SKY_PEDESTAL):
    """
    ctapipe EventType of the event type of a R1 or DL0 event message (CTAO event type),
    UNKNOWN if it is not a known type. The generic PEDESTAL events are of type ``pedestal_type``,
    as the pedestal events of the DigiCam camera events
    (see `sst1mpipe.io.sst1m_event_source.camera_event_type_to_event_type`).
    """
    try:
        event_type = EventType(value)
    except ValueError:
        return EventType.UNKNOWN
    if event_type == EventType.PEDESTAL:
        return pedestal_type
    return event_type


def decode_waveform(stored, data_stream):
    """
    Waveform from its stored values: ``stored / waveform_scale - waveform_offset``
    (CTAO R1/DL0 data model). Without data stream, the stored values are used.
    """
    waveform = stored.astype(np.float32)
    if data_stream is None:
        return waveform
    return waveform / data_stream.waveform_scale - data_stream.waveform_offset


def camera_config_container(message, data_level):
    """StreamCameraConfigContainer of a R1 or DL0 CameraConfiguration message"""
    config = StreamCameraConfigContainer(
        data_level=data_level,
        pixel_id_map=any_array_to_numpy(message.pixel_id_map),
        module_id_map=any_array_to_numpy(message.module_id_map),
        **{name: getattr(message, name) for name in CAMERA_CONFIG_FIELDS},
    )
    if data_level == "DL0":
        config.sampling_frequency = message.sampling_frequency
    return config


class ZMQEventSource(EventSource):
    """
    Event source of the telescope events sent in a ZMQ stream, e.g. by the camera server for the
    real time analysis.

    The source connects a PULL socket to ``input_url`` (``<transport>://<address>``, e.g.
    ``tcp://192.168.1.1:1986``) and reads the events until the end of the stream. It is a ctapipe
    I/O plugin (entry point ``ctapipe_io``): `ctapipe.io.EventSource` opens a ZMQ endpoint with it
    (see `is_compatible`).

    The messages of the stream (``CTAMessage``) are:

    - the DigiCam camera events (``CAMERA_EVENT``, ``DataModel.CameraEvent`` as in the zfits
      files), filling ``event.r0`` and the trigger as the
      `~sst1mpipe.io.sst1m_event_source.SST1MEventSource`. The event id is
      the SWAT array event id if the first event has one, the camera event number otherwise.
    - the DigiCam run header (``CAMERA_RUN_HEADER``, ``DataModel.CameraRunHeader``) of a
      telescope, available in ``run_headers``, giving the obs_id of its camera events
      (see ``run_header_obs_id``) if there is no data stream message.
    - the data stream of a telescope (``TELESCOPE_DATA_STREAM``, ``DL0_TELESCOPE_DATA_STREAM``):
      its scheduling and observation blocks and the encoding of the waveforms
      (``stored / waveform_scale - waveform_offset``)
    - the camera configuration (``CAMERA_CONFIG``, ``DL0_TELESCOPE_CAMERA_CONFIG``),
      available in ``camera_config``
    - the events (``R1_EVENT``, ``DL0_TELESCOPE_EVENT``), filling ``event.r1`` or ``event.dl0``,
      the event index and the trigger
    - ``END_OF_STREAM``, which ends the reading.

    The scheduling and observation blocks are only known once the data stream message is
    received; the type of the scheduling block is not sent and is ``scheduling_block_type``.
    The type of the pedestal events (internal triggers of the camera events, generic PEDESTAL
    events of the R1/DL0 events) is not sent either and is ``pedestal_event_type``.

    A stream contains the data of a single telescope, and the subarray of the source is this
    telescope: ``allowed_tels`` if it gives a single telescope, otherwise the telescope of the
    first messages of the stream (received when the subarray is first used, and kept for the
    event loop).

    Examples
    --------
    >>> from ctapipe.io import EventSource
    >>> with EventSource("tcp://192.168.1.1:1986") as source:  # doctest: +SKIP
    ...     for event in source:
    ...         print(event.index.event_id, event.dl0.trigger.event_type, event.dl0.trigger.tels_with_trigger)

    See Also
    --------
    sst1mpipe.io.sst1m_event_source.SST1MEventSource : the camera events of the zfits files
    """

    input_url = Unicode(
        info_text="URL of the input stream",
        help="TCP and port address for the input ZMQ stream. Example ``tcp://192.168.1.1:1986``",
    ).tag(config=True)

    subarray_file = Path(
        help="Path to the file containing the subarray-description.",
        default_value=SUBARRAY_FILE,
    ).tag(config=True)

    scheduling_block_type = UseEnum(
        SchedulingBlockType,
        default_value=SchedulingBlockType.OBSERVATION,
        help="Type of the scheduling blocks of the stream, which is not sent in the stream",
    ).tag(config=True)

    pedestal_event_type = UseEnum(
        EventType,
        default_value=EventType.SKY_PEDESTAL,
        help=(
            "Event type of the pedestal events of the stream, which is not sent in the stream:"
            " SKY_PEDESTAL, DARK_PEDESTAL (dark run) or ELECTRONIC_PEDESTAL (bias run)"
        ),
    ).tag(config=True)

    swapped_modules = List(
        trait=Dict(),
        default_value=[],
        help=(
            "Wrongly connected modules of the DigiCam camera events, see"
            " SST1MEventSource.swapped_modules"
        ),
    ).tag(config=True)

    def __init__(self, input_url=Undefined, config=None, parent=None, **kwargs):

        super().__init__(input_url=input_url, config=config, parent=parent, **kwargs)
        if self.pedestal_event_type not in PEDESTAL_EVENT_TYPES:
            raise ValueError(
                f"pedestal_event_type {self.pedestal_event_type.name} is not a pedestal event type:"
                f" {[event_type.name for event_type in PEDESTAL_EVENT_TYPES]}"
            )
        self._context = zmq.Context()
        self.socket = self._context.socket(zmq.PULL)
        self.socket.connect(self.input_url)
        self.log.info("Connect to socket %s", self.input_url)
        self._subarray = None
        # messages received before the event loop, to find the telescope of the stream
        self._pending_messages = deque()
        self._scheduling_blocks = {}
        self._observation_blocks = {}
        self._data_streams = {}
        self._camera_configs = {}
        self._end_of_stream = False
        self._pixel_order = partial(pixel_order, parse_swapped_modules(self.swapped_modules))
        self._swat_event_ids = None
        self._run_headers = {}
        self._run_obs_ids = {}

    @staticmethod
    def is_compatible(file_path) -> bool:
        """
        True for a ZMQ endpoint ``<transport>://<address>`` (see ``is_zmq_endpoint``),
        without opening a connection
        """
        return is_zmq_endpoint(file_path)

    @property
    def is_stream(self):
        """True: the events are received in a stream, whose length is not known"""
        return True

    @property
    def subarray(self) -> SubarrayDescription:
        """The telescope of the stream (see `stream_tel_id`)"""
        if self._subarray is None:
            subarray = SubarrayDescription.from_hdf(self.subarray_file)
            tel_id = self.stream_tel_id()
            if tel_id is None:
                self.log.warning("Telescope of the stream unknown, subarray of all the telescopes")
                self._subarray = subarray
            else:
                self._subarray = subarray.select_subarray([tel_id], name=subarray.name)
        return self._subarray

    def stream_tel_id(self):
        """
        Telescope of the stream: ``allowed_tels`` if it gives a single telescope, otherwise the
        telescope of the first messages giving one. These messages are kept for the event loop.
        None if the stream ends before.
        """
        if self.allowed_tels is not None and len(self.allowed_tels) == 1:
            return next(iter(self.allowed_tels))
        while True:
            data = self.socket.recv()
            self._pending_messages.append(data)
            message = CoreMessages_pb2.CTAMessage()
            message.ParseFromString(data)
            for msg_type, payload in zip(message.payload_type, message.payload_data, strict=True):
                if msg_type == CoreMessages_pb2.END_OF_STREAM:
                    return None
                tel_id = message_tel_id(msg_type, payload)
                if tel_id:
                    return tel_id

    def _receive(self):
        """Next message of the stream, first the messages already received"""
        if self._pending_messages:
            return self._pending_messages.popleft()
        return self.socket.recv()

    @property
    def observation_blocks(self) -> dict[int, ObservationBlockContainer]:
        """Observation blocks of the data streams received, by obs_id"""
        return self._observation_blocks

    @property
    def scheduling_blocks(self) -> dict[int, SchedulingBlockContainer]:
        """Scheduling blocks of the data streams received, by sb_id"""
        return self._scheduling_blocks

    @property
    def run_headers(self):
        """DigiCam run headers received (protozfits CameraRunHeader), by telescope id"""
        return self._run_headers

    @property
    def data_streams(self) -> dict[int, DataStream]:
        """Data streams received, by telescope id"""
        return self._data_streams

    @property
    def camera_config(self) -> dict[int, StreamCameraConfigContainer]:
        """Camera configurations received, by telescope id"""
        return self._camera_configs

    @property
    def is_simulation(self) -> bool:
        """False: the streams are real data"""
        return False

    @property
    def datalevels(self):
        """The data levels of the events of a stream: R0 (camera events), R1 or DL0"""
        return (DataLevel.R0, DataLevel.R1, DataLevel.DL0)

    def _generator(self):
        count = 0
        while not self._end_of_stream:
            message = CoreMessages_pb2.CTAMessage()
            message.ParseFromString(self._receive())
            for msg_type, payload in zip(message.payload_type, message.payload_data, strict=True):
                event = self._read_payload(msg_type, payload)
                if event is not None:
                    event.count = count
                    count += 1
                    yield event
                if self._end_of_stream:
                    break

    def _read_payload(self, msg_type, payload):
        """Read a payload of a message: the event for an event payload, None otherwise"""
        if msg_type == CoreMessages_pb2.CAMERA_EVENT:
            return self._camera_event(payload)
        if msg_type == CoreMessages_pb2.R1_EVENT:
            return self._r1_event(payload)
        if msg_type == CoreMessages_pb2.DL0_TELESCOPE_EVENT:
            return self._dl0_event(payload)
        if msg_type == CoreMessages_pb2.TELESCOPE_DATA_STREAM:
            stream = R1v1_pb2.TelescopeDataStream()
            stream.ParseFromString(payload)
            self._add_data_stream(stream, "R1")
        elif msg_type == CoreMessages_pb2.DL0_TELESCOPE_DATA_STREAM:
            stream = DL0v1_Telescope_pb2.DataStream()
            stream.ParseFromString(payload)
            self._add_data_stream(stream, "DL0")
        elif msg_type == CoreMessages_pb2.CAMERA_CONFIG:
            config = R1v1_pb2.CameraConfiguration()
            config.ParseFromString(payload)
            self._add_camera_config(config, "R1")
        elif msg_type == CoreMessages_pb2.DL0_TELESCOPE_CAMERA_CONFIG:
            config = DL0v1_Telescope_pb2.CameraConfiguration()
            config.ParseFromString(payload)
            self._add_camera_config(config, "DL0")
        elif msg_type == CoreMessages_pb2.CAMERA_RUN_HEADER:
            self._add_run_header(payload)
        elif msg_type == CoreMessages_pb2.END_OF_STREAM:
            self.log.info("End of stream received")
            self._end_of_stream = True
        else:
            self.log.debug("Message of type %d ignored", msg_type)
        return None

    def _add_run_header(self, payload):
        message = ProtoDataModel_pb2.CameraRunHeader()
        message.ParseFromString(payload)
        run_header = make_namedtuple(message)
        tel_id = run_header.telescopeID or run_header.telescope_id
        obs_id = run_header_obs_id(run_header)
        self._run_headers[tel_id] = run_header
        self._run_obs_ids[tel_id] = obs_id
        # blocks of the run, unless given by a data stream
        if obs_id not in self._observation_blocks:
            self._add_blocks(tel_id, sb_id=obs_id, obs_id=obs_id)
        self.log.info("Run header of telescope %d: run %d, obs_id %d", tel_id, run_header.runNumber, obs_id)

    def _add_blocks(self, tel_id, sb_id, obs_id):
        producer_id = f"SST1M-{tel_id}"
        self._scheduling_blocks[sb_id] = SchedulingBlockContainer(
            sb_id=np.uint64(sb_id), sb_type=self.scheduling_block_type, producer_id=producer_id,
        )
        self._observation_blocks[obs_id] = ObservationBlockContainer(
            obs_id=np.uint64(obs_id), sb_id=np.uint64(sb_id), producer_id=producer_id,
        )

    def _obs_id(self, tel_id, default=0):
        """obs_id of the events of the telescope: of its data stream, else of its run header"""
        data_stream = self._data_streams.get(tel_id)
        if data_stream is not None:
            return data_stream.obs_id
        return self._run_obs_ids.get(tel_id, default)

    def _add_data_stream(self, stream, data_level):
        tel_id = stream.tel_id
        data_stream = DataStream(
            tel_id=tel_id, sb_id=stream.sb_id, obs_id=stream.obs_id,
            waveform_scale=stream.waveform_scale or 1.0, waveform_offset=stream.waveform_offset,
        )
        self._data_streams[tel_id] = data_stream
        self._add_blocks(tel_id, sb_id=stream.sb_id, obs_id=stream.obs_id)
        self.log.info(
            "%s data stream of telescope %d: sb_id %d, obs_id %d, waveform scale %.2f, offset %.2f",
            data_level, tel_id, stream.sb_id, stream.obs_id, data_stream.waveform_scale, data_stream.waveform_offset,
        )

    def _add_camera_config(self, message, data_level):
        config = camera_config_container(message, data_level)
        self._camera_configs[config.tel_id] = config
        self.log.info(
            "%s camera configuration of telescope %d, local run id %d: data shape (%d, %d, %d)",
            data_level, config.tel_id, config.local_run_id,
            config.num_channels, config.num_pixels, config.num_samples_nominal,
        )

    def _fill_index_and_trigger(self, event, tel_id, event_id, obs_id, camera):
        event.index.event_id = event_id
        event.index.obs_id = obs_id
        tel_event = event.tel[tel_id]
        tel_event.index = TelescopeEventIndexContainer(obs_id=obs_id, event_id=event_id, tel_id=tel_id)
        if event.dl0 is None:
            event.dl0 = SubarrayDL0Container()
        if tel_event.dl0 is None:
            tel_event.dl0 = TelescopeDL0Container()
        event.dl0.trigger.event_type = camera.event_type
        event.dl0.trigger.time = camera.event_time
        event.tel[tel_id].dl0.trigger.time = camera.event_time
        event.tel[tel_id].dl0.trigger.event_type = camera.event_type
        event.dl0.trigger.tels_with_trigger = [tel_id]
        event.dl0.trigger.tels_with_data = [tel_id]

    def _camera_event(self, payload):
        """R0 event of a DigiCam camera event (DataModel.CameraEvent)"""
        message = ProtoDataModel_pb2.CameraEvent()
        message.ParseFromString(payload)
        camera_event = make_namedtuple(message)

        event = SST1MArrayEventContainer()
        tel_id = fill_r0_event(event, camera_event, self._pixel_order, pedestal_type=self.pedestal_event_type)

        # the event ids of the stream are the SWAT array event ids if the first event has one
        if self._swat_event_ids is None:
            self._swat_event_ids = camera_event.arrayEvtNum != 0
            self.log.info(
                "Event id of the camera events: %s",
                "SWAT array event id" if self._swat_event_ids else "camera event number",
            )
        event.index.event_id = camera_event.arrayEvtNum if self._swat_event_ids else camera_event.eventNumber
        event.index.obs_id = self._obs_id(tel_id)
        event.tel[tel_id].index.event_id = event.index.event_id
        event.tel[tel_id].index.obs_id = event.index.obs_id
        return event

    def _r1_event(self, payload):
        message = R1v1_pb2.Event()
        message.ParseFromString(payload)
        tel_id = message.tel_id
        n_channels, n_pixels, n_samples = message.num_channels, message.num_pixels, message.num_samples
        data_stream = self._data_streams.get(tel_id)

        event = SST1MArrayEventContainer()
        r1 = event.tel[tel_id].r1 = TelescopeR1Container()
        r1.event_type = stream_event_type(message.event_type, pedestal_type=self.pedestal_event_type)
        r1.event_time = ctao_high_res_to_time(message.event_time_s, message.event_time_qns)
        stored = any_array_to_numpy(message.waveform).reshape((n_channels, n_pixels, n_samples))
        r1.waveform = decode_waveform(stored, data_stream)
        r1.pedestal_intensity = any_array_to_numpy(message.pedestal_intensity).reshape((n_channels, n_pixels))
        r1.pixel_status = any_array_to_numpy(message.pixel_status)
        r1.first_cell_id = any_array_to_numpy(message.first_cell_id)
        r1.module_hires_local_clock_counter = any_array_to_numpy(message.module_hires_local_clock_counter)
        r1.calibration_monitoring_id = message.calibration_monitoring_id
        r1.selected_gain_channel = np.zeros(n_pixels, dtype=int)

        # obs_id of the data stream, or the local run id of the camera before the data stream
        obs_id = data_stream.obs_id if data_stream is not None else message.local_run_id
        self._fill_index_and_trigger(event, tel_id, message.event_id, obs_id, r1)
        return event

    def _dl0_event(self, payload):
        message = DL0v1_Telescope_pb2.Event()
        message.ParseFromString(payload)
        tel_id = message.tel_id
        n_channels, n_pixels, n_samples = message.num_channels, message.num_pixels_survived, message.num_samples
        data_stream = self._data_streams.get(tel_id)

        event = SST1MArrayEventContainer()
        event.tel[tel_id].dl0 = TelescopeDL0Container()
        dl0 = event.tel[tel_id].dl0.camera = DL0CameraContainer()
        dl0.event_type = stream_event_type(message.event_type, pedestal_type=self.pedestal_event_type)
        dl0.event_time = ctao_high_res_to_time(message.event_time_s, message.event_time_qns)
        stored = any_array_to_numpy(message.waveform).reshape((n_channels, n_pixels, n_samples))
        pedestal = any_array_to_numpy(message.pedestal_intensity).reshape((n_channels, n_pixels))
        dl0.waveform = decode_waveform(stored, data_stream) - pedestal[..., np.newaxis]
        dl0.pixel_status = any_array_to_numpy(message.pixel_status)
        dl0.first_cell_id = any_array_to_numpy(message.first_cell_id)
        dl0.calibration_monitoring_id = message.calibration_monitoring_id
        dl0.selected_gain_channel = np.zeros(n_pixels, dtype=int)

        obs_id = self._obs_id(tel_id)
        self._fill_index_and_trigger(event, tel_id, message.event_id, obs_id, dl0)
        return event

    def close(self):
        """Close the socket and the ZMQ context"""
        self.socket.close(linger=0)
        self._context.term()
        self.log.info("Closed ZMQ connection to %s", self.input_url)
