from __future__ import annotations

import numpy as np

from lcms_toolkit.core.models import PeakAnnotation


def nearest_peak(mz: np.ndarray, intensity: np.ndarray, target_mz: float, *, half_window: float | None = None) -> tuple[float, float]:
    """Return the nearest/local-maximum spectral point to ``target_mz``.

    If ``half_window`` is supplied, the highest-intensity point inside the
    window is preferred. This makes mouse annotation tolerant of clicking beside
    a narrow centroid peak.
    """
    x = np.asarray(mz, dtype=float)
    y = np.asarray(intensity, dtype=float)
    if x.ndim != 1 or y.ndim != 1 or x.size != y.size or x.size == 0:
        raise ValueError("A non-empty 1-D spectrum is required")
    if half_window is not None and half_window > 0:
        mask = np.abs(x - float(target_mz)) <= float(half_window)
        if np.any(mask):
            ids = np.flatnonzero(mask)
            j = ids[int(np.nanargmax(y[mask]))]
            return float(x[j]), float(y[j])
    j = int(np.nanargmin(np.abs(x - float(target_mz))))
    return float(x[j]), float(y[j])


def annotation_label(annotation: PeakAnnotation) -> str:
    text = annotation.label.strip() or annotation.assignment.strip()
    if text:
        return f"{text}\n{annotation.mz:.4f}"
    return f"{annotation.mz:.4f}"


def strongest_local_peaks(
    x: np.ndarray,
    y: np.ndarray,
    *,
    x_min: float | None = None,
    x_max: float | None = None,
    top_n: int = 12,
    min_relative_pct: float = 0.0,
    min_spacing: float | None = None,
) -> list[tuple[float, float]]:
    """Return strong local maxima for display annotation.

    This is intentionally a display helper, not a scientific peak-picking or
    identification algorithm. Peaks are ranked by intensity and greedily
    separated in x to reduce label collisions.
    """
    xx = np.asarray(x, dtype=float)
    yy = np.asarray(y, dtype=float)
    if xx.ndim != 1 or yy.ndim != 1 or xx.size != yy.size or xx.size == 0:
        return []
    mask = np.isfinite(xx) & np.isfinite(yy)
    if x_min is not None:
        mask &= xx >= float(x_min)
    if x_max is not None:
        mask &= xx <= float(x_max)
    ids = np.flatnonzero(mask)
    if ids.size == 0:
        return []
    if ids.size < 3:
        order = ids[np.argsort(yy[ids])[::-1]]
        return [(float(xx[i]), float(yy[i])) for i in order[:max(0, int(top_n))]]

    # Candidate local maxima inside the selected range. Include endpoints only
    # when they are genuinely stronger than their sole neighbor.
    cand = ids[(yy[ids] >= np.r_[yy[ids[0]], yy[ids[:-1]]]) & (yy[ids] >= np.r_[yy[ids[1:]], yy[ids[-1]]])]
    if cand.size == 0:
        return []
    base = float(np.nanmax(yy[ids]))
    if base > 0 and min_relative_pct > 0:
        cand = cand[yy[cand] >= base * float(min_relative_pct) / 100.0]
    if cand.size == 0:
        return []

    order = cand[np.argsort(yy[cand])[::-1]]
    if min_spacing is None:
        span = max(float(xx[ids[-1]] - xx[ids[0]]), 1e-12)
        min_spacing = span * 0.018
    selected: list[int] = []
    for i in order:
        if any(abs(float(xx[i] - xx[j])) < float(min_spacing) for j in selected):
            continue
        selected.append(int(i))
        if len(selected) >= max(0, int(top_n)):
            break
    selected.sort(key=lambda i: xx[i])
    return [(float(xx[i]), float(yy[i])) for i in selected]
