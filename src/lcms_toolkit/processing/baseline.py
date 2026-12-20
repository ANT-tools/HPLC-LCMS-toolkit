"""Non-destructive quantitative baseline estimation for general scientific traces.

AsLS estimates a smooth lower envelope using weighted least squares, with
second-derivative regularization respecting nonuniform X spacing. This is a
model-dependent estimate; users must inspect the fitted baseline before
quantitative interpretation of the corrected intensities.
"""
from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.ndimage import percentile_filter, gaussian_filter1d
from lcms_toolkit.processing.general_plot import GeneralTrace


def estimate_baseline(x, y, *, method="AsLS", lam=1e5, asymmetry=.01,
                      iterations=25, window=151, percentile=10.0):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.ndim != 1 or x.shape != y.shape or len(x) < 6:
        raise ValueError("Baseline correction needs at least 6 X/Y measurements")
    if not np.all(np.isfinite(x)):
        raise ValueError("Baseline correction requires finite X coordinates")
    good = np.isfinite(y)
    if good.sum() < 6:
        raise ValueError("Baseline correction needs at least 6 finite Y measurements")
    order = np.argsort(x, kind="stable")
    xs, ys, valid = x[order], y[order], good[order]
    if np.any(np.diff(xs) <= 0):
        raise ValueError("Baseline correction requires distinct X values (duplicate X coordinates found)")
    filled = np.interp(xs, xs[valid], ys[valid])
    if method == "AsLS":
        lam = float(lam)
        asymmetry = float(asymmetry)
        iterations = int(iterations)
        if not np.isfinite(lam) or lam <= 0 or not 0 < asymmetry < 1 or not 1 <= iterations <= 200:
            raise ValueError("Invalid AsLS parameters: lambda > 0, 0 < asymmetry < 1, iterations 1–200")
        n = len(xs)
        # Normalize the X spacing, so lambda roughly retains its usual meaning
        # on a spectrum measured in cm^-1 vs another axis unit.
        h = np.diff(xs) / np.mean(np.diff(xs))
        left = 2.0 / (h[:-1] * (h[:-1] + h[1:]))
        center = -2.0 / (h[:-1] * h[1:])
        right = 2.0 / (h[1:] * (h[:-1] + h[1:]))
        r = np.repeat(np.arange(n-2), 3)
        c = np.column_stack((np.arange(n-2),np.arange(1,n-1),np.arange(2,n))).ravel()
        d = sparse.coo_matrix((np.column_stack((left,center,right)).ravel(),(r,c)),shape=(n-2,n)).tocsc()
        penalty = (lam * (d.T @ d)).tocsc()
        w = valid.astype(float)
        z = filled.copy()
        for _ in range(iterations):
            znew = spsolve(penalty + sparse.diags(w,format="csc"), w * filled)
            if not np.all(np.isfinite(znew)):
                raise ArithmeticError("AsLS baseline fit failed; change lambda or choose Rolling percentile")
            new_w = np.where(valid, np.where(ys > znew, asymmetry, 1.0-asymmetry), 0.0)
            if np.max(np.abs(znew-z)) <= 1e-7 * max(1, np.max(np.abs(znew))):
                z = znew
                break
            w, z = new_w, znew
    elif method == "Rolling percentile":
        window = int(window)
        percentile = float(percentile)
        if window < 3 or window > 10001 or not 0 <= percentile <= 50:
            raise ValueError("Rolling baseline needs window 3–10001 and percentile 0–50")
        if window % 2 == 0:
            window += 1
        z = gaussian_filter1d(percentile_filter(filled,percentile,size=window,mode="nearest"),
                              sigma=max(1,window/8), mode="nearest")
    else:
        raise ValueError(f"Unknown baseline method: {method}")
    result = np.empty_like(y, dtype=float)
    result[order] = z
    return result


def correct_baseline(trace: GeneralTrace, *, method="AsLS", lam=1e5,
                     asymmetry=.01, iterations=25, window=151, percentile=10.0):
    base = estimate_baseline(trace.x,trace.y, method=method,lam=lam,asymmetry=asymmetry,
                             iterations=iterations,window=window,percentile=percentile)
    settings = (f"AsLS baseline: lambda={float(lam):g}, p={float(asymmetry):g}, iterations={int(iterations)}"
                if method == "AsLS" else f"Rolling percentile baseline: percentile={percentile:g}, window={window:d}")
    common = dict(x=trace.x.copy(),x_label=trace.x_label,y_label=trace.y_label,
                  source=trace.source,derived=True,processing=list(trace.processing)+[settings],
                  line_width=trace.line_width,line_style=trace.line_style,opacity=trace.opacity)
    baseline = GeneralTrace(name=f"{trace.name} [fitted baseline]",y=base,color="#BD8A14",**common)
    corrected = GeneralTrace(name=f"{trace.name} [baseline corrected]",y=trace.y-base,color="#278F70",**common)
    baseline.visible = False
    return baseline, corrected
