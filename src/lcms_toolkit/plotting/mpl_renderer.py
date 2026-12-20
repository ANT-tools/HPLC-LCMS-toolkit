"""Matplotlib kwargs for General Plot, shared marker choices with live Qt."""
from __future__ import annotations

from lcms_toolkit.plotting.markers import MARKERS, resolve_marker
from lcms_toolkit.plotting.settings import matplotlib_linestyle


def general_mpl_kwargs(trace, settings, rendered_color: str, line_scale: float = 1.0) -> dict:
    marker = resolve_marker(settings, trace, rendered_color)
    return {
        "linewidth": float(trace.line_width) * float(line_scale),
        "color": rendered_color,
        "linestyle": matplotlib_linestyle(trace.line_style) if marker.lines else "None",
        "marker": MARKERS[marker.shape][1] if marker.points else None,
        "markersize": marker.size,
        "markerfacecolor": rendered_color if marker.filled else "none",
        "markeredgecolor": marker.edge_color,
        "markeredgewidth": marker.edge_width,
        "alpha": trace.opacity,
    }
