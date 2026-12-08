"""Good time intervals (GTI) from the results of the data quality metrics"""
import numpy as np
from astropy.table import QTable
from astropy.time import Time

__all__ = ["good_time_intervals", "intersect_time_intervals"]


def _table(intervals):
    start, stop = np.array(intervals, dtype=np.float64).reshape(-1, 2).T
    return QTable(dict(start=Time(start, format="unix_tai"), stop=Time(stop, format="unix_tai")))


def good_time_intervals(results):
    """
    Good time intervals of a telescope: from the first to the last chunk of the metrics, without
    the chunks which fail their criteria (``overall_pass`` false) of any metric.

    Parameters
    ----------
    results: list of astropy.table.Table
        results of the metrics of the telescope (time_start, time_end, overall_pass per chunk)

    Returns
    -------
    astropy.table.QTable
        start and stop (astropy Time) of the intervals
    """
    start = min(Time(t["time_start"]).unix_tai.min() for t in results)
    stop = max(Time(t["time_end"]).unix_tai.max() for t in results)
    bad = sorted(
        (s, e)
        for t in results
        for s, e, ok in zip(Time(t["time_start"]).unix_tai, Time(t["time_end"]).unix_tai, t["overall_pass"], strict=True)
        if not ok
    )
    good = []
    for s, e in bad:
        if s > start:
            good.append((start, s))
        start = max(start, e)
    if stop > start:
        good.append((start, stop))
    return _table(good)


def intersect_time_intervals(*gtis):
    """Intersection of the good time intervals of several telescopes (stereo GTI)"""
    intervals = [(s, e) for s, e in zip(gtis[0]["start"].unix_tai, gtis[0]["stop"].unix_tai, strict=True)]
    for gti in gtis[1:]:
        intervals = [
            (max(s, s2), min(e, e2))
            for s, e in intervals
            for s2, e2 in zip(gti["start"].unix_tai, gti["stop"].unix_tai, strict=True)
            if max(s, s2) < min(e, e2)
        ]
    return _table(sorted(intervals))
