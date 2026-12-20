from __future__ import annotations

from dataclasses import replace
import numpy as np

from lcms_toolkit.core.models import OverlayTrace


def transform_overlay_trace(trace: OverlayTrace, *, normalize: str = "none", offset: float = 0.0) -> OverlayTrace:
    """Return a display-only transformed copy of an overlay trace.

    ``normalize`` may be ``none`` or ``maximum``.  Transformations never mutate
    the captured numerical trace.
    """
    y = np.asarray(trace.y, dtype=float).copy()
    mode = normalize.lower().strip()
    if mode in {"maximum", "max", "100"}:
        finite = y[np.isfinite(y)]
        scale = float(np.max(np.abs(finite))) if finite.size else 0.0
        if scale > 0:
            y = y / scale * 100.0
    elif mode not in {"none", "raw"}:
        raise ValueError(f"Unknown overlay normalization: {normalize}")
    if offset:
        y = y + float(offset)
    return replace(trace, y=y)


def overlay_display_traces(
    traces: list[OverlayTrace],
    *,
    normalize: str = "none",
    vertical_offset: float = 0.0,
) -> list[OverlayTrace]:
    visible = [t for t in traces if t.visible]
    if not visible:
        return []
    kinds = {t.kind.upper() for t in visible}
    if len(kinds) != 1:
        raise ValueError("MS spectra and HPLC chromatograms cannot share the same overlay axes")
    if kinds == {"HPLC"} and normalize.lower().strip() in {"none", "raw"}:
        units = {t.ylabel.strip() for t in visible if t.ylabel.strip()}
        if len(units) > 1:
            raise ValueError("Raw HPLC overlay traces use different detector units. Normalize each trace to 100% or hide traces until the units match.")
    out: list[OverlayTrace] = []
    for i, trace in enumerate(visible):
        out.append(transform_overlay_trace(trace, normalize=normalize, offset=i * vertical_offset + float(trace.vertical_offset)))
    return out
