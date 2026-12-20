"""Shared tick positioning policies for pyqtgraph previews and Matplotlib exports."""
from __future__ import annotations

import math
import numpy as np


def tick_values(low: float, high: float, mode: str = "Auto", step: float = 1.0,
                max_ticks: int = 24) -> tuple[float, list[float]] | None:
    """Return (spacing, exact positions); None leaves the backend's auto locator.

    Integer mode never returns fractional positions; on a narrow range (3–5)
    this gives 3, 4, 5.  Large ranges are thinned to avoid crowding and GUI freezes.
    """
    if mode == "Auto":
        return None
    if not (math.isfinite(low) and math.isfinite(high)):
        return None
    low, high = sorted((float(low), float(high)))
    if mode == "Integers":
        spacing = max(1, math.ceil((high - low) / max(1, max_ticks - 1)))
        # Always use integral ticks, including when zoomed between two integers.
        first = math.ceil(low / spacing) * spacing
    elif mode == "Fixed step":
        if not math.isfinite(step) or step <= 0:
            return None
        spacing = float(step)
        spacing *= max(1, math.ceil((high-low) / (spacing * max(1,max_ticks-1))))
        first = math.ceil((low - abs(spacing)*1e-9) / spacing) * spacing
    else:
        return None
    if first > high:
        return spacing, []
    count = max(0, min(max_ticks, int(math.floor((high - first) / spacing + 1e-8)) + 1))
    values = (first + np.arange(count, dtype=float) * spacing).tolist()
    return float(spacing), [float(round(v, 12)) for v in values if low - 1e-9 <= v <= high + 1e-9]


def tick_label(value: float) -> str:
    if abs(value - round(value)) < 1e-9:
        return str(int(round(value)))
    return f"{value:.9f}".rstrip("0").rstrip(".")
