from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np


@dataclass
class GeneralTrace:
    name: str
    x: np.ndarray
    y: np.ndarray
    x_label: str
    y_label: str
    source: str = ""
    derived: bool = False
    processing: list[str] = field(default_factory=list)
    color: str = "#4C78A8"
    line_width: float = 1.2
    line_style: str = "Solid"
    opacity: float = 1.0
    visible: bool = True
    vertical_offset: float = 0.0
    auto_color: bool = True  # use publication-style cycle unless explicitly overridden
    # Optional per-trace visual overrides; None inherits the global Plot Editor.
    marker_shape: str | None = None
    marker_size: float | None = None
    marker_filled: bool | None = None
    marker_edge_color: str | None = None
    marker_edge_width: float | None = None
    trace_mode: str | None = None

    # Optional asymmetric uncertainties in native coordinate units.
    y_error_low: np.ndarray | None = None
    y_error_high: np.ndarray | None = None
    x_error_low: np.ndarray | None = None
    x_error_high: np.ndarray | None = None
    error_display: str = "None"  # None / Bars / Band
    error_origin: str = ""

    def __post_init__(self):
        self.x = np.asarray(self.x, dtype=float)
        self.y = np.asarray(self.y, dtype=float)
        if self.x.ndim != 1 or self.y.ndim != 1 or self.x.size != self.y.size:
            raise ValueError("General trace x/y must be equal-length 1-D arrays")
        for attr in ("y_error_low","y_error_high","x_error_low","x_error_high"):
            arr=getattr(self,attr)
            if arr is not None:
                arr=np.asarray(arr,dtype=float)
                if arr.shape!=self.y.shape or np.any(np.isfinite(arr)&(arr<0)) or np.any(np.isinf(arr)):
                    raise ValueError(f"Invalid trace uncertainty {attr}")
                setattr(self,attr,arr)
        if self.error_display not in {"None","Bars","Band"}:
            raise ValueError("Unrecognized uncertainty display")


def normalize_trace(y: np.ndarray, mode: str, *, x: np.ndarray | None = None) -> np.ndarray:
    y = np.asarray(y, dtype=float)
    if mode == "Maximum to 100%":
        m = np.nanmax(np.abs(y)) if y.size else 0.0
        return y if not np.isfinite(m) or m == 0 else y / m * 100.0
    if mode == "Area to 1":
        # Genuine area normalization in X units, not a sum of Y samples.
        # The X coordinate is mandatory: unequal sampling intervals matter.
        if x is None:
            raise ValueError("Area normalization requires the X coordinates")
        x = np.asarray(x, dtype=float)
        if x.shape != y.shape:
            raise ValueError("X/Y shapes differ for area normalization")
        good = np.isfinite(x) & np.isfinite(y)
        if np.count_nonzero(good) < 2:
            return y.copy()
        # Integrate only adjacent *measured* points. Missing measurements
        # must not be bridged or counted as zero-concentration observations.
        pairs = good[:-1] & good[1:]
        area = float(np.sum(0.5 * (np.abs(y[:-1][pairs]) + np.abs(y[1:][pairs])) *
                            np.abs(np.diff(x)[pairs])))
        return y.copy() if not np.isfinite(area) or area <= 0 else y / area
    return y.copy()


def subtract_trace(sample: GeneralTrace, reference: GeneralTrace, *, name: str | None = None) -> GeneralTrace:
    if sample.x.size < 2 or reference.x.size < 2:
        raise ValueError("Both traces need at least two X points for subtraction")
    order = np.argsort(reference.x)
    rx = reference.x[order]; ry = reference.y[order]
    finite = np.isfinite(rx) & np.isfinite(ry)
    rx, ry = rx[finite], ry[finite]
    if rx.size < 2:
        raise ValueError("Reference must contain at least two finite X/Y measurements")
    # Repeated reference coordinates would otherwise use an arbitrary last row.
    unique, reverse, counts = np.unique(rx, return_inverse=True, return_counts=True)
    if unique.size != rx.size:
        ry = np.bincount(reverse, weights=ry) / counts
        rx = unique
    if rx.size < 2:
        raise ValueError("Reference must contain at least two distinct X values")
    interp = np.interp(sample.x, rx, ry, left=np.nan, right=np.nan)
    y = sample.y - interp
    return GeneralTrace(
        name=name or f"{sample.name} − {reference.name}", x=sample.x.copy(), y=y,
        x_label=sample.x_label, y_label=sample.y_label, source=sample.source, derived=True,
        processing=list(sample.processing)+[f"Subtract reference: {reference.name}"]+
                   (["Uncertainty not propagated: reference subtraction creates correlated/interpolated noise"]
                    if any(getattr(t,"y_error_low") is not None or getattr(t,"x_error_low") is not None
                           for t in (sample,reference)) else []),
        color=sample.color, line_width=sample.line_width, line_style=sample.line_style, opacity=sample.opacity,
        auto_color=sample.auto_color, marker_shape=sample.marker_shape,
        marker_size=sample.marker_size, marker_filled=sample.marker_filled,
        marker_edge_color=sample.marker_edge_color, marker_edge_width=sample.marker_edge_width,
        trace_mode=sample.trace_mode,
    )


def _odd_window(window: int, n: int) -> int:
    w = max(3, int(window))
    if w % 2 == 0: w += 1
    if n < 3: return 1
    if w > n: w = n if n % 2 else n - 1
    return max(1, w)


def smooth_trace(trace: GeneralTrace, method: str, window: int = 9, polyorder: int = 3) -> GeneralTrace:
    # The unusual default expression above is intentionally avoided at runtime;
    # normalize immediately so this module stays compatible with old saved calls.
    window = int(window)
    y = np.asarray(trace.y, dtype=float)
    if method == "Moving average":
        w = max(1, min(int(window), y.size))
        # Avoid zero-padding attenuation at the boundaries and avoid treating
        # absent values as zero. Never modify the input signal.
        kernel = np.ones(w, dtype=float)
        valid = np.isfinite(y)
        numerator = np.convolve(np.where(valid, y, 0.0), kernel, mode="same")
        denominator = np.convolve(valid.astype(float), kernel, mode="same")
        ys = np.divide(numerator, denominator, out=np.full(y.size, np.nan), where=denominator > 0)
        ys[~valid] = np.nan
        desc = f"Moving average, window={w}"
    elif method == "Gaussian":
        w = _odd_window(window, y.size)
        if w <= 1: ys = y.copy()
        else:
            sigma = max(w / 6.0, 0.5)
            xx = np.arange(w) - w // 2
            kernel = np.exp(-0.5 * (xx / sigma) ** 2); kernel /= kernel.sum()
            valid = np.isfinite(y)
            numerator = np.convolve(np.where(valid, y, 0.0), kernel, mode="same")
            denominator = np.convolve(valid.astype(float), kernel, mode="same")
            ys = np.divide(numerator, denominator, out=np.full(y.size, np.nan), where=denominator > 0)
            ys[~valid] = np.nan
        desc = f"Gaussian smoothing, window={w}"
    elif method == "Savitzky–Golay":
        try:
            from scipy.signal import savgol_filter
        except Exception as exc:
            raise RuntimeError("Savitzky–Golay smoothing requires scipy. Install with: python -m pip install scipy") from exc
        w = _odd_window(window, y.size)
        p = min(max(1, int(polyorder)), max(1, w-1))
        if w < 3:
            ys = y.copy()
        elif np.all(np.isfinite(y)):
            ys = savgol_filter(y, w, p, mode="interp")
        else:
            # Apply independently to finite runs, never smooth across missing
            # measurements or fabricate an observation in a NaN gap.
            ys = y.copy()
            good = np.isfinite(y)
            bounds = np.flatnonzero(np.diff(np.r_[False, good, False]))
            for lo, hi in zip(bounds[::2], bounds[1::2]):
                length = hi - lo
                local_w = _odd_window(w, length)
                if local_w >= 3:
                    ys[lo:hi] = savgol_filter(y[lo:hi], local_w, min(p, local_w-1), mode="interp")
        desc = f"Savitzky–Golay, window={w}, polyorder={p}"
    else:
        raise ValueError(f"Unknown smoothing method: {method}")
    return GeneralTrace(
        name=f"{trace.name} [{method}]", x=trace.x.copy(), y=ys, x_label=trace.x_label,
        y_label=trace.y_label, source=trace.source, derived=True,
        processing=list(trace.processing)+[desc]+
                   (["Uncertainty not propagated through smoothing; original error bars retained on source trace"]
                    if trace.y_error_low is not None or trace.x_error_low is not None else []),
        color=trace.color, line_width=trace.line_width,
        line_style=trace.line_style, opacity=trace.opacity, auto_color=trace.auto_color,
        marker_shape=trace.marker_shape, marker_size=trace.marker_size,
        marker_filled=trace.marker_filled, marker_edge_color=trace.marker_edge_color,
        marker_edge_width=trace.marker_edge_width, trace_mode=trace.trace_mode,
    )
