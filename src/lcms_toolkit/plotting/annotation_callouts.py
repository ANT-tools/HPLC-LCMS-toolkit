"""Screen-space annotation geometry, independent of Qt and Matplotlib.

A callout ring stays slightly above the *measured* peak rather than masking it.
Two distinct thin leader segments identify the source peak without a line
through the ring interior. Everything is display-only and unit tested.
"""
from __future__ import annotations

RING_LIFT_PX = 16.0
RING_DIAMETER_PX = 11.0
RING_RADIUS_PX = RING_DIAMETER_PX / 2.0
TEXT_GAP_PX = 4.0

def ring_segment_offsets() -> tuple[float, float]:
    """Pixels above actual apex: upper ring edge, lower ring edge."""
    return RING_LIFT_PX + RING_RADIUS_PX, RING_LIFT_PX - RING_RADIUS_PX

def annotation_label_gap() -> float:
    """Pixels from the apex up to the first label baseline."""
    return RING_LIFT_PX + RING_RADIUS_PX + TEXT_GAP_PX

def callout_scene_segments(apex_y: float, label_bottom_y: float | None = None):
    """Return device-y stem segments (screen +Y is downward)."""
    upper,lower=ring_segment_offsets()
    segments=[(apex_y,apex_y-lower)]
    if label_bottom_y is not None and label_bottom_y < apex_y-upper-2.0:
        segments.append((apex_y-upper,label_bottom_y+2.0))
    return tuple(segments)
