"""Logical error per cycle and the suppression factor Λ, following the paper's methods.

A memory experiment run for t cycles ends with a logical error with probability p_L(t). The logical
fidelity F(t) = 1 - 2 p_L(t) decays as A (1 - 2ε)^t, where ε is the logical error per cycle and A
absorbs state preparation and measurement. One point alone gives
ε = ½(1 - (1 - 2 p_L)^(1/t)) (paper, section VI.2). Over several round counts, ln F is linear in
t with slope ln(1 - 2ε); the fit itself is done on p_L (see `fit_eps`).

Λ is the factor by which ε falls when the distance grows by two: a weighted linear regression of
ln ε_d on (d + 1) / 2, slope m = -ln Λ (paper, section VI.1).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import curve_fit


@dataclass(frozen=True)
class Estimate:
    value: float
    stderr: float


def eps_from_point(p_logical: float, rounds: int) -> float:
    """Error per cycle from a single experiment (paper, section VI.2)."""
    return 0.5 * (1.0 - (1.0 - 2.0 * p_logical) ** (1.0 / rounds))


def _weighted_line(x: np.ndarray, y: np.ndarray, sigma: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Least squares y = a + b x with known per-point sigma. Returns ([a, b], covariance)."""
    w = 1.0 / sigma**2
    design = np.column_stack([np.ones_like(x), x])
    normal = design.T @ (design * w[:, None])
    cov = np.linalg.inv(normal)
    coef = cov @ (design.T @ (w * y))
    return coef, cov


def fit_eps(rounds, errors, shots) -> Estimate:
    """Fit ε from (rounds, logical errors, shots) of one code and basis.

    The model p_L(t) = ½(1 - A (1 - 2ε)^t) is fitted to p_L directly, by weighted nonlinear least
    squares with binomial uncertainties. Fitting ln(1 - 2 p_L) instead would be linear, but at a
    small distance and 250 rounds p_L reaches 0.5 within sampling noise, the fidelity can come out
    zero or negative, and its logarithm is undefined exactly where the code has stopped working.
    """
    t = np.asarray(rounds, dtype=float)
    k = np.asarray(errors, dtype=float)
    n = np.asarray(shots, dtype=float)
    if t.size < 2:
        raise ValueError("fitting ε needs at least two round counts")
    p = k / n
    # A point with zero errors would get zero variance, so p is floored at half an error.
    p_w = np.clip(p, 0.5 / n, 1.0 - 0.5 / n)
    sigma = np.sqrt(p_w * (1.0 - p_w) / n)

    # Start from the log-linear fit over the points whose fidelity is clearly positive.
    good = (1.0 - 2.0 * p) > 0.1
    if good.sum() >= 2:
        slope, intercept = np.polyfit(t[good], np.log(1.0 - 2.0 * p[good]), 1)
        start = (float(np.exp(intercept)), float(0.5 * (1.0 - np.exp(slope))))
    else:
        start = (1.0, 0.01)

    def model(tt, amp, eps):
        return 0.5 * (1.0 - amp * (1.0 - 2.0 * eps) ** tt)

    (_amp, eps), cov = curve_fit(
        model, t, p, p0=start, sigma=sigma, absolute_sigma=True,
        bounds=([0.0, 0.0], [1.5, 0.5]),
    )
    return Estimate(float(eps), float(np.sqrt(cov[1, 1])))


def fit_lambda(distances, eps, eps_stderr) -> Estimate:
    """Λ from ε_d at several distances (paper, section VI.1)."""
    d = np.asarray(distances, dtype=float)
    e = np.asarray(eps, dtype=float)
    de = np.asarray(eps_stderr, dtype=float)
    if d.size < 2:
        raise ValueError("fitting Λ needs at least two distances")
    coef, cov = _weighted_line((d + 1.0) / 2.0, np.log(e), de / e)
    m, dm = coef[1], np.sqrt(cov[1, 1])
    lam = float(np.exp(-m))
    return Estimate(lam, float(lam * dm))
