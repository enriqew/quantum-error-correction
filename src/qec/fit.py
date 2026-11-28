"""Logical error per cycle and the suppression factor Λ, following the paper's methods.

A memory experiment run for t cycles ends with a logical error with probability p_L(t). The logical
fidelity F(t) = 1 - 2 p_L(t) decays as A (1 - 2ε)^t, where ε is the logical error per cycle and A
absorbs state preparation and measurement. One point alone gives
ε = ½(1 - (1 - 2 p_L)^(1/t)) (paper, section VI.2). Over several round counts, ln F is linear in
t with slope ln(1 - 2ε), fitted by weighted least squares with binomial uncertainties.

Λ is the factor by which ε falls when the distance grows by two: a weighted linear regression of
ln ε_d on (d + 1) / 2, slope m = -ln Λ (paper, section VI.1).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Estimate:
    value: float
    stderr: float


def eps_from_point(p_logical: float, rounds: int) -> float:
    """Error per cycle from a single experiment (paper, section VI.2)."""
    return 0.5 * (1.0 - (1.0 - 2.0 * p_logical) ** (1.0 / rounds))


def _weighted_line(
    x: np.ndarray, y: np.ndarray, sigma: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Least squares y = a + b x with known per-point sigma. Returns ([a, b], covariance)."""
    w = 1.0 / sigma**2
    design = np.column_stack([np.ones_like(x), x])
    normal = design.T @ (design * w[:, None])
    cov = np.linalg.inv(normal)
    coef = cov @ (design.T @ (w * y))
    return coef, cov


def fit_eps(rounds, errors, shots, inflate: bool = True) -> Estimate:
    """Fit ε from (rounds, logical errors, shots) of one code and basis.

    As the paper does (supplement, section VI.A): a line fitted to ln(1 - 2 p_L) against t,
    weighted by binomial uncertainties, slope ln(1 - 2ε). Points whose fidelity 1 - 2 p_L is not
    positive have no logarithm: at a small distance, many rounds and a weaker decoder, p_L reaches
    0.5 within sampling noise. They are dropped, and the fit needs two points left.

    With `inflate`, the uncertainty is widened by the excess residuals, as the paper does to account
    for device drift over the sweep: by the square root of the reduced chi-squared, when above one.
    """
    t = np.asarray(rounds, dtype=float)
    k = np.asarray(errors, dtype=float)
    n = np.asarray(shots, dtype=float)
    p = k / n
    fidelity = 1.0 - 2.0 * p
    keep = fidelity > 0
    if keep.sum() < 2:
        raise ValueError("fitting ε needs at least two round counts with positive fidelity")
    t, p, n, fidelity = t[keep], p[keep], n[keep], fidelity[keep]
    # var(F) = 4 p (1 - p) / n; var(ln F) = var(F) / F^2. A point with zero errors would get zero
    # variance, so p is floored at half an error for the weight only.
    p_w = np.maximum(p, 0.5 / n)
    sigma = np.sqrt(4.0 * p_w * (1.0 - p_w) / n) / fidelity
    y = np.log(fidelity)
    coef, cov = _weighted_line(t, y, sigma)
    slope, dslope = coef[1], float(np.sqrt(cov[1, 1]))
    if inflate and t.size > 2:
        chi2 = float((((y - (coef[0] + slope * t)) / sigma) ** 2).sum())
        dslope *= max(1.0, np.sqrt(chi2 / (t.size - 2)))
    eps = 0.5 * (1.0 - np.exp(slope))
    return Estimate(float(eps), float(0.5 * np.exp(slope) * dslope))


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
