"""Good time intervals (GTI) from the results of the data quality metrics"""
import numpy as np
from astropy.table import QTable
from astropy.time import Time

__all__ = ["good_time_intervals", "intersect_time_intervals"]


def _table(intervals):
    start, stop = np.array(intervals, dtype=np.float64).reshape(-1, 2).T
    return QTable(dict(start=Time(start, format="unix_tai"), stop=Time(stop, format="unix_tai")))


def _merge(intervals, tolerance):
    """Union of intervals (start, stop), the intervals separated by less than ``tolerance`` merged"""
    merged = []
    for s, e in sorted(intervals):
        if merged and s - merged[-1][1] <= tolerance:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return merged


def good_time_intervals(results, tolerance=10.0):
    """
    Good time intervals of a telescope: the time covered by passing chunks (``overall_pass``) of
    every metric, without the chunks which fail any metric. The time not covered by a metric (no
    chunk, e.g. no pedestal events) is not good. The passing chunks of a metric separated by less
    than ``tolerance`` (s) are merged (gap between the last event of a chunk and the first of the next).

    Parameters
    ----------
    results: list of astropy.table.Table
        results of the metrics of the telescope (time_start, time_end, overall_pass per chunk)
    tolerance: float
        maximum gap (s) between two passing chunks of a metric merged in one interval

    Returns
    -------
    astropy.table.QTable
        start and stop (astropy Time) of the intervals
    """
    covered, bad = [], []
    for table in results:
        chunks = zip(Time(table["time_start"]).unix_tai, Time(table["time_end"]).unix_tai, table["overall_pass"], strict=True)
        passing = []
        for s, e, ok in chunks:
            (passing if ok else bad).append((s, e))
        covered.append(_table(_merge(passing, tolerance)))
    good = intersect_time_intervals(*covered)
    # without the failing chunks (rolling chunks of a metric can overlap passing ones)
    intervals = []
    for s, e in zip(good["start"].unix_tai, good["stop"].unix_tai, strict=True):
        for bs, be in _merge(bad, 0.0):
            if bs > s:
                intervals.append((s, min(bs, e)))
            s = max(s, be)
            if s >= e:
                break
        if e > s:
            intervals.append((s, e))
    return _table(intervals)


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
