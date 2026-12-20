"""Shared plotting symbol policy for live pyqtgraph and Matplotlib export.

All supported symbols are available in pyqtgraph 0.13.7 and Matplotlib.
The actual scientific X/Y arrays are not modified by any appearance setting.
"""
from __future__ import annotations

from dataclasses import dataclass

# GUI name -> (pyqtgraph glyph, Matplotlib glyph)
MARKERS = {
    "Circle": ("o", "o"),
    "Square": ("s", "s"),
    "Triangle up": ("t1", "^"),
    "Triangle down": ("t", "v"),
    "Triangle left": ("t3", "<"),
    "Triangle right": ("t2", ">"),
    "Diamond": ("d", "D"),
    "Pentagon": ("p", "p"),
    "Hexagon": ("h", "h"),
    "Star": ("star", "*"),
    "Plus": ("+", "+"),
    "Cross": ("x", "x"),
}

@dataclass(frozen=True)
class MarkerAppearance:
    mode: str
    shape: str
    size: float
    filled: bool
    edge_color: str
    edge_width: float

    @property
    def lines(self) -> bool:
        return self.mode != "Points only"

    @property
    def points(self) -> bool:
        return self.mode != "Lines only"


def resolve_marker(settings, trace, rendered_color: str) -> MarkerAppearance:
    """Trace overrides (when specified) win over global plot defaults."""
    def choose(field, fallback):
        value = getattr(trace, field, None)
        return fallback if value is None else value
    mode = choose("trace_mode", settings.general_trace_mode)
    shape = choose("marker_shape", settings.general_marker_shape)
    if shape not in MARKERS:
        shape = "Circle"
    if mode not in {"Points only", "Lines + points", "Lines only"}:
        mode = "Points only"
    return MarkerAppearance(
        mode=mode, shape=shape,
        size=float(choose("marker_size", settings.general_marker_size)),
        filled=bool(choose("marker_filled", settings.general_marker_filled)),
        edge_color=str(choose("marker_edge_color", rendered_color)),
        edge_width=float(choose("marker_edge_width", settings.general_marker_edge_width)),
    )
