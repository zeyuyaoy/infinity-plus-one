"""Fit log counts against log box sizes.

The dimension estimate is the negative fitted slope. Fit diagnostics
describe deterministic counts. See docs/methodology.md for interpretation.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

WINDOW_PRESETS = {
    "full": slice(None),
    "coarse": slice(0, 5),
    "fine": slice(5, 10),
}
SLIDING_WIDTH = 5


@dataclass
class RegressionResult:
    """Diagnostics of one least-squares fit of ln N against ln epsilon."""

    slope: float
    intercept: float
    r2: float
    residuals: np.ndarray
    rmse: float
    max_residual: float
    d_est: float
    signed_error: float
    abs_error: float
    rel_error: float
    std_err: float


def fit_scaling_relationship(
        log_eps: np.ndarray,
        log_counts: np.ndarray,
        theoretical_dimension: float | None = None,
) -> RegressionResult:
    """Fit log counts against log box sizes and return the slope and diagnostics.

    If given a reference dimension, report signed, absolute and relative
    errors. The textbook slope standard error describes residual size here.
    """
    x = np.asarray(log_eps, dtype=float)
    y = np.asarray(log_counts, dtype=float)
    m = len(x)
    if m < 2:
        raise ValueError("need at least two scales")
    xc, yc = x - x.mean(), y - y.mean()
    sxx, syy = xc @ xc, yc @ yc
    if sxx == 0:
        raise ValueError("need at least two distinct scales")
    slope = (xc @ yc) / sxx
    intercept = y.mean() - slope * x.mean()
    residuals = y - (intercept + slope * x)
    sse = residuals @ residuals
    r2 = 1.0 - sse / syy if syy > 0 else 1.0
    std_err = np.sqrt(sse / ((m - 2) * sxx)) if m > 2 else float("nan")
    d_est = -slope
    if theoretical_dimension is None:
        signed = abs_err = rel = float("nan")
    else:
        signed = d_est - theoretical_dimension
        abs_err = abs(signed)
        rel = abs_err / theoretical_dimension if theoretical_dimension != 0 else float("nan")
    return RegressionResult(
        slope=slope,
        intercept=intercept,
        r2=r2,
        residuals=residuals,
        rmse=float(np.sqrt(sse / m)),
        max_residual=float(np.max(np.abs(residuals))),
        d_est=d_est,
        signed_error=signed,
        abs_error=abs_err,
        rel_error=rel,
        std_err=std_err,
    )


def local_slopes(log_eps: np.ndarray, log_counts: np.ndarray) -> pd.DataFrame:
    """Return negative secant slopes between adjacent log box sizes.

    Sort by log box size and report each slope at its logarithmic midpoint
    in the log_epsilon_mid and local_dimension columns.
    """
    order = np.argsort(log_eps)
    x = np.asarray(log_eps, dtype=float)[order]
    y = np.asarray(log_counts, dtype=float)[order]
    return pd.DataFrame(
        {
            "log_epsilon_mid": (x[:-1] + x[1:]) / 2,
            "local_dimension": -np.diff(y) / np.diff(x),
        }
    )


def _row(name: str, res: RegressionResult) -> dict:
    return {
        "window": name,
        "slope": res.slope,
        "intercept": res.intercept,
        "r2": res.r2,
        "rmse": res.rmse,
        "max_residual": res.max_residual,
        "d_est": res.d_est,
        "signed_error": res.signed_error,
        "abs_error": res.abs_error,
        "rel_error": res.rel_error,
        "std_err": res.std_err,
    }


def summarize_windows(
        log_eps: np.ndarray,
        log_counts: np.ndarray,
        theoretical_dimension: float | None = None,
) -> pd.DataFrame:
    """Fit preset and sliding windows to counts ordered from coarse to fine.

    For ten scales, the first and last sliding windows duplicate the coarse
    and fine presets. Use the sliding labels alone to summarise that family.
    """
    rows = []
    n = len(log_eps)
    for name, sl in WINDOW_PRESETS.items():
        if (sl.stop or n) <= n and len(log_eps[sl]) >= 2:
            rows.append(_row(name, fit_scaling_relationship(log_eps[sl], log_counts[sl], theoretical_dimension)))
    for i in range(n - SLIDING_WIDTH + 1):
        sl = slice(i, i + SLIDING_WIDTH)
        rows.append(
            _row(
                f"slide_{i + 1}_to_{i + SLIDING_WIDTH}",
                fit_scaling_relationship(log_eps[sl], log_counts[sl], theoretical_dimension),
            )
        )
    return pd.DataFrame(rows)
