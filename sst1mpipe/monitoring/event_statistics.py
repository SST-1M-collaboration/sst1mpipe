"""
Event rates and statistics of the events per chunk of a run, for the data quality
(sst1mpipe-monitoring, checked by sst1mpipe-data-quality)
"""
import astropy.units as u
import numpy as np
from astropy.table import QTable
from astropy.time import Time

__all__ = ["compute_event_rates", "compute_pedestal_statistics"]


def _chunk_table(time, event_id, starts):
    """Chunk columns of ctapipe (time_start, time_end, event_id_start, event_id_end) of the chunks starting at ``starts``"""
    ends = np.append(starts[1:], len(time)) - 1
    return QTable(dict(
        time=Time(time[ends], format="unix_tai"),
        time_start=Time(time[starts], format="unix_tai"),
        time_end=Time(time[ends], format="unix_tai"),
        event_id_start=event_id[starts],
        event_id_end=event_id[ends],
    )), starts, ends


def compute_event_rates(time, camera_event_number, is_cosmic, chunk_duration=10 * u.s, triggered_patches=None):
    """
    Rates of the events of a telescope in chunks of ``chunk_duration``, from the time (unix TAI, s)
    and camera event number of the recorded events, in the order of the camera event number:

    - ``n_events``, ``n_cosmic``: recorded events, and those which are not pedestal events
    - ``live_fraction``: recorded events / camera event numbers of the chunk (the events not
      recorded, e.g. busy, are missing camera event numbers)
    - ``elapsed_time``, ``live_time`` = elapsed_time * live_fraction
    - ``cosmic_rate``: cosmic events per second of live time (Hz), to compare with the trigger
      rate of the simulated protons
    - ``pedestal_rate``: pedestal events per second of elapsed time (Hz), the rate of the pedestal trigger
    - with ``triggered_patches`` ((n_events, n_patches) bool, e.g. `~sst1mpipe.io.sst1m_event_source.triggered_patches`):
      ``patch_rate`` (n_patches) events triggered by each patch per second of live time (Hz), and
      ``max_patch_rate``, the rate of the noisiest patch
    """
    time = np.asarray(time, dtype=np.float64)
    number = np.asarray(camera_event_number, dtype=np.int64)
    is_cosmic = np.asarray(is_cosmic, dtype=bool)
    order = np.argsort(number, kind="stable")
    time, number, is_cosmic = time[order], number[order], is_cosmic[order]
    if triggered_patches is not None:
        triggered_patches = np.asarray(triggered_patches, dtype=bool)[order]
    chunk = np.floor((time - time[0]) / chunk_duration.to_value(u.s))
    starts = np.flatnonzero(np.diff(chunk, prepend=-1) != 0)
    table, starts, ends = _chunk_table(time, number, starts)
    n_events = ends - starts + 1
    # the events between the first and the last of the chunk, and the time between them
    n_numbers = number[ends] - number[starts]
    elapsed = time[ends] - time[starts]
    with np.errstate(invalid="ignore", divide="ignore"):
        live_fraction = np.where(n_numbers > 0, (n_events - 1) / n_numbers, np.nan)
        table["n_events"] = n_events
        table["n_cosmic"] = np.add.reduceat(is_cosmic.astype(np.int64), starts)
        table["elapsed_time"] = elapsed * u.s
        table["live_fraction"] = live_fraction
        table["live_time"] = elapsed * live_fraction * u.s
        table["cosmic_rate"] = (table["n_cosmic"] / table["live_time"]).to(u.Hz)
        table["pedestal_rate"] = ((table["n_events"] - table["n_cosmic"]) / table["elapsed_time"]).to(u.Hz)
        if triggered_patches is not None:
            n_triggers = np.add.reduceat(triggered_patches.astype(np.int64), starts, axis=0)
            table["patch_rate"] = (n_triggers / table["live_time"][:, None]).to(u.Hz)
            table["max_patch_rate"] = table["patch_rate"].max(axis=1)
    table["is_valid"] = np.isfinite(live_fraction) & (elapsed > 0)
    return table


def compute_pedestal_statistics(time, event_id, survived, raised_fraction, chunk_size=100):
    """
    Statistics of the cleaning of the pedestal events of a telescope in chunks of ``chunk_size``
    pedestal events: ``pedestal_survival_fraction`` (pedestal events with pixels surviving the
    cleaning) and ``raised_threshold_fraction`` (mean fraction of the pixels whose picture
    threshold is raised by the NSBImageCleaner, NaN without it), the events in time order
    """
    time = np.asarray(time, dtype=np.float64)
    event_id = np.asarray(event_id)
    survived = np.asarray(survived, dtype=np.float64)
    raised_fraction = np.asarray(raised_fraction, dtype=np.float64)
    table, starts, ends = _chunk_table(time, event_id, np.arange(0, len(time), chunk_size))
    n = ends - starts + 1
    table["n_pedestals"] = n
    table["pedestal_survival_fraction"] = np.add.reduceat(survived, starts) / n
    table["raised_threshold_fraction"] = np.add.reduceat(raised_fraction, starts) / n
    table["is_valid"] = n == chunk_size
    return table
