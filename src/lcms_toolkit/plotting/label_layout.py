"""Device-pixel label layout shared by Qt and Matplotlib MS figures.

This does not alter measured peak coordinates, label text, or saved annotation
positions.  It chooses a temporary display position, keeping manually placed
labels fixed.  Coordinates are screen/display pixels, with Y increasing down.
"""
from __future__ import annotations

from dataclasses import dataclass
import math


@dataclass(frozen=True)
class Box:
    left: float
    top: float
    width: float
    height: float

    @property
    def right(self) -> float:
        return self.left + self.width

    @property
    def bottom(self) -> float:
        return self.top + self.height


def overlap_area(a: Box, b: Box, margin: float = 0.0) -> float:
    """Area of two rectangles, enlarging the second by a safety margin."""
    return max(0.0, min(a.right, b.right + margin) - max(a.left, b.left - margin)) * max(
        0.0, min(a.bottom, b.bottom + margin) - max(a.top, b.top - margin)
    )


def place_label(anchor_x: float, anchor_y: float, width: float, height: float,
                bounds: Box, occupied: list[Box] | tuple[Box, ...] = (),
                peak_obstacles: list[Box] | tuple[Box, ...] = (),
                gap: float = 8.0) -> Box:
    """Choose a label rectangle near a peak without crossing existing labels.

    The first candidate is centered just above the peak.  Subsequent
    candidates search to either side and higher up; if none is completely
    free, pick the position with the smallest overlap and displacement.
    The coordinate geometry is independent of the Qt/Matplotlib backends.
    """
    if not all(math.isfinite(z) for z in (anchor_x, anchor_y, width, height)):
        raise ValueError("Label coordinates and size must be finite")
    if width <= 0 or height <= 0 or bounds.width <= 0 or bounds.height <= 0:
        raise ValueError("Label dimensions and plotting bounds must be positive")
    width = min(width, bounds.width)
    height = min(height, bounds.height)
    g = max(2.0, gap)
    candidates = []
    # Above the target is preferred; horizontal choices avoid neighbors.
    for level in range(4):
        top = anchor_y - g - height - level * (height + 5.0)
        for dx in (0.0, width * .65 + g, -width * .65 - g,
                   width * 1.3 + 2*g, -width * 1.3 - 2*g):
            candidates.append((anchor_x - width / 2 + dx, top))
    # Only use below-peak positions if the upper half of the plot is crowded.
    for level in range(2):
        top = anchor_y + g + level * (height + 5.0)
        for dx in (width * .65 + g, -width * .65 - g, 0.0):
            candidates.append((anchor_x - width / 2 + dx, top))

    best = None
    best_cost = float("inf")
    for index, (left, top) in enumerate(candidates):
        # Clamp to the visible data rectangle rather than allowing clipping.
        left = min(max(left, bounds.left), bounds.right - width)
        top = min(max(top, bounds.top), bounds.bottom - height)
        box = Box(left, top, width, height)
        label_clash = sum(overlap_area(box, other, margin=4) for other in occupied)
        peak_clash = sum(overlap_area(box, other, margin=2) for other in peak_obstacles)
        # Strongly prioritize avoiding labels, then real spectral peak strokes.
        travel = math.hypot((left + width / 2 - anchor_x) / max(width, 1),
                            (top + height + g - anchor_y) / max(height, 1))
        cost = label_clash * 500 + peak_clash * 12 + travel + index * .0005
        if cost < best_cost:
            best_cost = cost
            best = box
    assert best is not None
    return best



def place_vertical_label(anchor_x: float, anchor_y: float, width: float, height: float,
                         bounds: Box, occupied=(), peak_obstacles=(), *,
                         gap: float = 8.0, max_levels: int = 10) -> Box | None:
    """Position a spectral label ABOVE its true peak without changing its X.

    This is deliberately not the 2-D greedy layout above. A label for m/z 161
    must never visually migrate to a nearby m/z 173 peak. We search vertically
    upward in display pixels. If the plot is too crowded or the label cannot fit
    horizontally, return None: automatic labels may be hidden, but never falsely
    attributed to another peak. Persistent user labels may be shown at their
    original coordinates instead of being silently hidden.
    """
    if not all(math.isfinite(v) for v in
               (anchor_x, anchor_y, width, height, bounds.left, bounds.top,
                bounds.width, bounds.height, gap)):
        raise ValueError("Invalid non-finite label placement input")
    if min(width, height, bounds.width, bounds.height) <= 0:
        raise ValueError("Label dimensions and bounds must be positive")
    left = anchor_x - width / 2.0
    if left < bounds.left or left + width > bounds.right:
        return None
    # The nearest free vertical position takes precedence; do not drift in X.
    distance = max(2.0, float(gap))
    step = height + 7.0
    for level in range(max(1, int(max_levels))):
        top = anchor_y - distance - height - level * step
        if top < bounds.top:
            break
        if top + height > bounds.bottom:
            continue
        box = Box(left, top, width, height)
        if any(overlap_area(box, other, margin=3.0) > 0 for other in occupied):
            continue
        if any(overlap_area(box, other, margin=2.0) > 0 for other in peak_obstacles):
            continue
        return box
    return None
