from __future__ import annotations

from collections import OrderedDict
from dataclasses import dataclass
import weakref
import numpy as np

from lcms_toolkit.core.models import MSChannel


@dataclass(frozen=True)
class AggregatedSpectrum:
    mz: np.ndarray
    intensity: np.ndarray
    method: str
    scan_count: int
    time_range: tuple[float, float]


@dataclass
class _PreparedChannel:
    """Cached binned representation of one immutable MS channel.

    Native ChemStation scans are sparse and can have slightly different m/z
    coordinates. Preparing the common grid once makes repeated RT-window
    aggregation substantially faster, which is especially useful for the
    interactive LC-MS region selector.
    """

    channel_ref: weakref.ReferenceType
    times: np.ndarray
    mz: np.ndarray
    matrix: np.ndarray
    cumulative_sum: np.ndarray


_MAX_CACHE_ENTRIES = 12
_MAX_CACHE_BYTES = 384 * 1024 * 1024  # Avoid retaining multiple giant MS matrices.


def _prepared_bytes(prepared: _PreparedChannel) -> int:
    return (prepared.times.nbytes + prepared.mz.nbytes +
            prepared.matrix.nbytes + prepared.cumulative_sum.nbytes)


def _cache_bytes() -> int:
    return sum(_prepared_bytes(v) for v in _PREPARED_CACHE.values())
_PREPARED_CACHE: "OrderedDict[tuple[int, int], _PreparedChannel]" = OrderedDict()
_CACHE_HITS = 0
_CACHE_MISSES = 0


def clear_aggregation_cache() -> None:
    """Drop prepared MS matrices used for interactive aggregation."""
    global _CACHE_HITS, _CACHE_MISSES
    _PREPARED_CACHE.clear()
    _CACHE_HITS = 0
    _CACHE_MISSES = 0


def aggregation_cache_info() -> dict[str, int]:
    return {
        "entries": len(_PREPARED_CACHE),
        "hits": _CACHE_HITS,
        "misses": _CACHE_MISSES,
        "prepared_bytes": _cache_bytes(),
    }


def _prepare_channel(channel: MSChannel, mz_decimals: int) -> _PreparedChannel:
    global _CACHE_HITS, _CACHE_MISSES
    key = (id(channel), int(mz_decimals))
    cached = _PREPARED_CACHE.get(key)
    if cached is not None and cached.channel_ref() is channel:
        _CACHE_HITS += 1
        _PREPARED_CACHE.move_to_end(key)
        return cached

    _CACHE_MISSES += 1
    if not channel.scans:
        raise ValueError("MS channel contains no scans")

    times = np.fromiter((s.time_min for s in channel.scans), dtype=float, count=len(channel.scans))
    # The acquisition is normally time ordered; sort defensively without
    # mutating the immutable source channel.
    order = np.argsort(times, kind="stable")
    ordered_scans = [channel.scans[int(i)] for i in order]
    times = times[order]

    rounded_blocks = [np.round(s.mz, mz_decimals) for s in ordered_scans]
    all_mz = np.unique(np.concatenate(rounded_blocks))
    matrix = np.zeros((len(ordered_scans), all_mz.size), dtype=float)

    # One Python loop per scan, but all m/z placement within a scan is
    # vectorized. This replaces the old inner Python loop over every peak.
    for row, (scan, rounded_mz) in enumerate(zip(ordered_scans, rounded_blocks)):
        cols = np.searchsorted(all_mz, rounded_mz)
        np.add.at(matrix[row], cols, scan.intensity)

    # Prefix sums make repeated mean/sum queries over arbitrary RT windows O(M)
    # in the number of m/z bins rather than O(scans*M).
    cumulative = np.empty((matrix.shape[0] + 1, matrix.shape[1]), dtype=float)
    cumulative[0] = 0.0
    np.cumsum(matrix, axis=0, out=cumulative[1:])

    prepared = _PreparedChannel(weakref.ref(channel), times, all_mz, matrix, cumulative)
    # Large single runs still require working memory for aggregation, but
    # are not left resident after the calculation. Smaller runs are LRU-cached
    # within a predictable memory budget to keep the GUI responsive.
    if _prepared_bytes(prepared) <= _MAX_CACHE_BYTES:
        _PREPARED_CACHE[key] = prepared
        _PREPARED_CACHE.move_to_end(key)
        while (len(_PREPARED_CACHE) > _MAX_CACHE_ENTRIES or
               _cache_bytes() > _MAX_CACHE_BYTES):
            _PREPARED_CACHE.popitem(last=False)
    return prepared


def _window_indices(times: np.ndarray, time_min: float | None, time_max: float | None) -> tuple[int, int]:
    lo = 0 if time_min is None else int(np.searchsorted(times, float(time_min), side="left"))
    hi = times.size if time_max is None else int(np.searchsorted(times, float(time_max), side="right"))
    lo = max(0, min(lo, times.size))
    hi = max(lo, min(hi, times.size))
    return lo, hi


def aggregate_channel(
    channel: MSChannel,
    method: str = "mean",
    *,
    time_min: float | None = None,
    time_max: float | None = None,
    mz_decimals: int = 2,
) -> AggregatedSpectrum:
    """Aggregate sparse native scans on a cached common m/z grid.

    Missing bins are treated as zero signal, matching the behavior of earlier
    toolkit versions. The source scans remain immutable. Repeated aggregation
    of the same channel (for example while moving an LC retention-time region)
    reuses the prepared scan matrix and prefix sums.
    """
    prepared = _prepare_channel(channel, mz_decimals)
    lo, hi = _window_indices(prepared.times, time_min, time_max)
    if hi <= lo:
        raise ValueError("No scans in the selected time range")

    count = hi - lo
    method_key = method.lower()
    if method_key in {"mean", "sum"}:
        agg = prepared.cumulative_sum[hi] - prepared.cumulative_sum[lo]
        if method_key == "mean":
            agg = agg / float(count)
        else:
            # Make an owned array; the prefix subtraction above already is one,
            # but keep the contract explicit.
            agg = np.asarray(agg, dtype=float)
    else:
        selected = prepared.matrix[lo:hi]
        if method_key == "median":
            agg = np.median(selected, axis=0)
        elif method_key in {"max", "maximum"}:
            agg = selected.max(axis=0)
            method_key = "max"
        else:
            raise ValueError(f"Unknown aggregation method: {method}")

    return AggregatedSpectrum(
        mz=prepared.mz,
        intensity=np.asarray(agg, dtype=float),
        method=method_key,
        scan_count=count,
        time_range=(float(prepared.times[lo]), float(prepared.times[hi - 1])),
    )
