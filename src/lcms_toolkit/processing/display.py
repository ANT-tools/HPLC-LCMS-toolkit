from __future__ import annotations

import numpy as np


def minmax_decimate(x, y, max_points: int = 12000):
    """Fast peak-preserving display-only decimation.

    Raw arrays are never modified and remain the source for calculations and
    publication export. v0.4.2 replaces the former Python bucket loop with a
    vectorized block reduction, which is much faster for long DAD traces.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.ndim != 1 or y.ndim != 1 or x.size != y.size:
        raise ValueError("x and y must be equal-length 1-D arrays")
    n = x.size
    if max_points < 4 or n <= max_points:
        return x, y

    # Preserve missing-value breaks in the decimated trace: without a NaN
    # sentinel, a line-mode preview might incorrectly connect measurements
    # separated by a missing interval. Include one NaN per affected block.
    if np.any(~np.isfinite(y)):
        target_blocks = max(2, max_points // 3)
        block = max(1, int(np.ceil(n / target_blocks)))
        nblocks = int(np.ceil(n / block))
        padded = nblocks * block
        yy = np.full(padded, np.nan)
        yy[:n] = y
        yy = yy.reshape(nblocks, block)
        indices = np.arange(padded).reshape(nblocks, block)
        valid_pos = indices < n
        good = np.isfinite(yy) & valid_pos
        lo = np.argmin(np.where(good, yy, np.inf), axis=1)
        hi = np.argmax(np.where(good, yy, -np.inf), axis=1)
        missing = ~np.isfinite(yy) & valid_pos
        has_missing = missing.any(axis=1)
        first_gap = np.argmax(missing, axis=1)
        base = np.arange(nblocks) * block
        representative = np.stack((base + lo, base + hi, base + first_gap), axis=1)
        present = np.stack((good.any(axis=1), good.any(axis=1), has_missing), axis=1)
        selected = representative[present]
        selected = np.unique(selected[selected < n])
        return x[selected], y[selected]

    # Two representatives (min and max) per fixed-size block.
    target_blocks = max(2, max_points // 2)
    block = max(1, int(np.ceil(n / target_blocks)))
    nblocks = int(np.ceil(n / block))
    padded = nblocks * block

    yy = np.full(padded, np.nan, dtype=float)
    yy[:n] = y
    yy = yy.reshape(nblocks, block)
    finite = np.isfinite(yy)
    # Replace all-NaN padding safely for argmin/argmax; those rows occur only
    # beyond real data and are removed by the final index mask.
    min_work = np.where(finite, yy, np.inf)
    max_work = np.where(finite, yy, -np.inf)
    i_min = np.argmin(min_work, axis=1)
    i_max = np.argmax(max_work, axis=1)
    base = np.arange(nblocks, dtype=int) * block
    idx_min = base + i_min
    idx_max = base + i_max

    first = np.minimum(idx_min, idx_max)
    second = np.maximum(idx_min, idx_max)
    idx = np.empty(nblocks * 2, dtype=int)
    idx[0::2] = first
    idx[1::2] = second
    idx = idx[idx < n]
    # Remove duplicate min/max indices from flat blocks without an expensive
    # global sort (indices are already block ordered).
    if idx.size > 1:
        keep = np.r_[True, idx[1:] != idx[:-1]]
        idx = idx[keep]
    return x[idx], y[idx]
