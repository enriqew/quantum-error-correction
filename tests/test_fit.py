import numpy as np
import pytest

from qec.fit import eps_from_point, fit_eps, fit_lambda

ROUNDS = [10, 30, 50, 70, 90, 110, 130, 150, 170, 190, 210, 230, 250]
SHOTS = 50_000


def p_logical(eps, rounds, spam=0.98):
    return 0.5 * (1.0 - spam * (1.0 - 2.0 * eps) ** np.asarray(rounds, dtype=float))


def test_single_point_inverts_the_decay():
    for eps in (1e-3, 3e-3, 7e-3):
        for t in (1, 13, 250):
            assert eps_from_point(p_logical(eps, t, spam=1.0), t) == pytest.approx(eps)


def test_exact_points_give_eps_exactly():
    eps = 1.71e-3
    k = p_logical(eps, ROUNDS) * SHOTS
    assert fit_eps(ROUNDS, k, [SHOTS] * len(ROUNDS)).value == pytest.approx(eps, rel=1e-9)


def test_stderr_covers_the_truth_at_its_nominal_rate():
    # Binomial samples at the real dataset's round counts and shots: the pull (estimate - truth)
    # / stderr should look like a standard normal, so about 68% fall within one stderr.
    rng = np.random.default_rng(7)
    eps = 3.0e-3
    p = p_logical(eps, ROUNDS)
    pulls = []
    for _ in range(400):
        k = rng.binomial(SHOTS, p)
        est = fit_eps(ROUNDS, k, [SHOTS] * len(ROUNDS), inflate=False)
        pulls.append((est.value - eps) / est.stderr)
    pulls = np.array(pulls)
    assert abs(pulls.mean()) < 0.2
    assert 0.85 < pulls.std() < 1.15


def test_drops_points_without_positive_fidelity():
    # The last point has p_L above 0.5: no logarithm, so it is left out, not clipped.
    eps = 7e-3
    k = list(p_logical(eps, ROUNDS[:-1]) * SHOTS) + [25_100]
    assert fit_eps(ROUNDS, k, [SHOTS] * len(ROUNDS)).value == pytest.approx(eps, rel=1e-9)


def test_needs_two_usable_points():
    with pytest.raises(ValueError):
        fit_eps([10, 20], [100, 26_000], [50_000, 50_000])


def test_lambda_from_exact_geometric_suppression():
    lam, c = 2.04, 0.03
    d = np.array([3, 5, 7])
    eps = c / lam ** ((d + 1) / 2)
    est = fit_lambda(d, eps, eps * 0.01)
    assert est.value == pytest.approx(lam, rel=1e-9)
    assert est.stderr > 0
