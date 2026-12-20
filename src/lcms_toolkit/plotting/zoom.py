"""GUI-independent zoom geometry used for pointer-anchored scientific plotting."""
from __future__ import annotations

import math


def zoom_range(lo: float, hi: float, anchor: float, factor: float) -> tuple[float, float]:
    """Zoom a numeric axis while keeping *anchor* stationary on screen.

    A factor below one zooms in, above one zooms out. The anchor is allowed
    outside the visible range (the same behavior as many scientific plotters).
    """
    lo = float(lo); hi = float(hi); anchor = float(anchor); factor = float(factor)
    if not all(math.isfinite(v) for v in (lo, hi, anchor, factor)) or hi <= lo or factor <= 0:
        raise ValueError("Finite increasing bounds, finite anchor and positive factor required")
    new_lo = anchor + (lo - anchor) * factor
    new_hi = anchor + (hi - anchor) * factor
    if new_hi <= new_lo or not all(math.isfinite(v) for v in (new_lo, new_hi)):
        raise ValueError("Zoom would create an invalid axis range")
    return new_lo, new_hi
