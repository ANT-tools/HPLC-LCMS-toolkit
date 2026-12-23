"""Non-destructive, explicitly labelled uncertainty for General Plot data.

No uncertainty is inferred from a single spectrum or from distinct timepoints.
Each array stores an absolute nonnegative extent in the trace's Y or X units.
"""
from __future__ import annotations

from dataclasses import replace
import numpy as np
from scipy.stats import t as student_t
from .general_plot import GeneralTrace, normalize_trace


def _validate(values, n: int, name: str):
    if values is None:
        return None
    out = np.asarray(values, dtype=float)
    if out.ndim != 1 or len(out) != n:
        raise ValueError(f"{name} must be a 1-D array of {n} values")
    if np.any(np.isfinite(out) & (out < 0)) or np.any(np.isinf(out)):
        raise ValueError(f"{name} must contain non-negative finite values or NaN")
    return out.copy()


def with_errors(trace: GeneralTrace, *, y_low=None, y_high=None, x_low=None, x_high=None,
                display: str = "Bars", origin: str = "User-supplied") -> GeneralTrace:
    """Return a new trace with uncertainties; preserve original intensity values."""
    n = len(trace.x)
    ylo = _validate(y_low, n, "Y lower uncertainty")
    yhi = _validate(y_high, n, "Y upper uncertainty")
    xlo = _validate(x_low, n, "X lower uncertainty")
    xhi = _validate(x_high, n, "X upper uncertainty")
    if ylo is not None and yhi is None:
        yhi = ylo.copy()
    if yhi is not None and ylo is None:
        ylo = yhi.copy()
    if xlo is not None and xhi is None:
        xhi = xlo.copy()
    if xhi is not None and xlo is None:
        xlo = xhi.copy()
    if display not in {"Bars", "Band", "None"}:
        raise ValueError(f"Invalid uncertainty display: {display}")
    if display == "Band" and ylo is None:
        raise ValueError("A shaded band requires Y uncertainty")
    return replace(trace, y_error_low=ylo, y_error_high=yhi, x_error_low=xlo, x_error_high=xhi,
                   error_display=display, error_origin=origin)


def constant_errors(trace: GeneralTrace, value: float, *, kind: str = "Absolute", axis: str = "Y", display: str = "Bars") -> GeneralTrace:
    """Absolute constant or percent-of-|signal| errors, NOT measured replicate SD."""
    if not np.isfinite(value) or value < 0:
        raise ValueError("Uncertainty must be nonnegative and finite")
    if kind not in {"Absolute", "Percent"}:
        raise ValueError("kind must be Absolute or Percent")
    if axis not in {"X", "Y"}:
        raise ValueError("axis must be X or Y")
    values = np.full(len(trace.x), value, dtype=float) if kind == "Absolute" else np.abs(trace.x if axis == "X" else trace.y) * value / 100.0
    args = {"x_low": values} if axis == "X" else {"y_low": values}
    return with_errors(trace, **args, display=display, origin=f"Assumed {kind.lower()} {axis}-uncertainty ({value:g}{'%' if kind=='Percent' else ''})")


def from_replicates(traces: list[GeneralTrace], *, statistic: str = "SD", display: str = "Bars", name: str | None = None) -> GeneralTrace:
    """Calculate sample SD/SEM/t-based 95%-CI or min/max around the mean.

    Requires matching independent *replicate* X values; no resampling or use
    of measurements taken at different reaction timepoints.
    """
    if len(traces) < 2:
        raise ValueError("At least two independent replicate traces are required")
    x = traces[0].x
    for tr in traces[1:]:
        if len(tr.x) != len(x) or not np.allclose(tr.x, x, rtol=0, atol=1e-8, equal_nan=True):
            raise ValueError("Replicate X coordinates must align; do not combine different timepoints")
    values = np.vstack([t.y for t in traces])
    n = np.sum(np.isfinite(values), axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.divide(np.nansum(values, axis=0), n, out=np.full(len(x), np.nan), where=n>0)
        sd = np.sqrt(np.divide(np.nansum(np.where(np.isfinite(values), (values-mean)**2, 0.0), axis=0), n-1,
                               out=np.full(len(x), np.nan), where=n>1))
    if statistic == "SD":
        low = high = sd
    elif statistic == "SEM":
        low = high = sd / np.sqrt(np.maximum(n, 1))
    elif statistic == "95% CI":
        low = high = student_t.ppf(.975, np.maximum(n-1, 1)) * sd / np.sqrt(np.maximum(n, 1))
    elif statistic == "Range":
        low = np.empty(len(x)); high = np.empty(len(x))
        for j in range(len(x)):
            good = values[:, j][np.isfinite(values[:, j])]
            low[j] = mean[j]-np.min(good) if len(good)>=2 else np.nan
            high[j] = np.max(good)-mean[j] if len(good)>=2 else np.nan
    else:
        raise ValueError(f"Unknown replicate statistic: {statistic}")
    new = replace(traces[0], name=name or f"Mean ± {statistic} ({len(traces)} replicates)",
                  x=x.copy(), y=mean, derived=True, source="",
                  processing=[f"Mean of {len(traces)} user-selected replicate traces; {statistic}; per-point n={n.tolist()}"],
                  visible=True)
    return with_errors(new, y_low=low, y_high=high, display=display,
                       origin=f"{statistic} from independent replicates (n={len(traces)}; per-point n may vary)")


def display_factor(trace: GeneralTrace, normalization_mode: str) -> float:
    """Multiplicative scaling used by the live General Plot view (offset is additive)."""
    if normalization_mode == "Maximum to 100%":
        m = float(np.nanmax(np.abs(trace.y))) if trace.y.size else 0.0
        return 100.0/m if np.isfinite(m) and m>0 else 1.0
    if normalization_mode == "Area to 1":
        x, y = trace.x, trace.y
        good = np.isfinite(x) & np.isfinite(y)
        adjacent = good[:-1] & good[1:]
        area = float(np.sum((np.abs(y[:-1][adjacent])+np.abs(y[1:][adjacent]))*.5*np.abs(np.diff(x)[adjacent])))
        return 1/area if np.isfinite(area) and area>0 else 1.0
    return 1.0


def present_errors(trace: GeneralTrace, normalization_mode: str = "None") -> dict[str, np.ndarray | None]:
    factor=abs(display_factor(trace, normalization_mode))
    return {"y_low":None if trace.y_error_low is None else trace.y_error_low*factor,
            "y_high":None if trace.y_error_high is None else trace.y_error_high*factor,
            "x_low":trace.x_error_low, "x_high":trace.x_error_high}


def draw_mpl_errors(ax, trace: GeneralTrace, y: np.ndarray, normalization_mode: str,
                    *, color: str | None = None):
    """Draw matching uncertainties in the Matplotlib publication export."""
    if trace.error_display == "None":
        return
    err = present_errors(trace, normalization_mode)
    color = color or trace.color
    valid = np.isfinite(trace.x) & np.isfinite(y)
    if err['y_low'] is not None:
        valid &= np.isfinite(err['y_low']) & np.isfinite(err['y_high'])
    if err['x_low'] is not None:
        valid &= np.isfinite(err['x_low']) & np.isfinite(err['x_high'])
    x=trace.x[valid]; yy=y[valid]
    if not len(x):return
    if trace.error_display == "Band" and err['y_low'] is not None:
        ax.fill_between(x, yy-err['y_low'][valid], yy+err['y_high'][valid],color=color,alpha=.18,linewidth=0)
        # X error bars remain visible even when Y uncertainty is a band.
        if err['x_low'] is None:return
    yerr=None if err['y_low'] is None or trace.error_display=="Band" else np.vstack([err['y_low'][valid],err['y_high'][valid]])
    xerr=None if err['x_low'] is None else np.vstack([err['x_low'][valid],err['x_high'][valid]])
    if yerr is not None or xerr is not None:
        ax.errorbar(x,yy,yerr=yerr,xerr=xerr,fmt="none",ecolor=color,elinewidth=.85,capsize=2,alpha=.75)
