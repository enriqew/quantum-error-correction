"""The repetition code's aggregation on rows built from a known Λ: ε per distance, Λ per basis and
their mean, the upper bound where no error was seen, and the per-sample record."""

import pytest

from qec import repetition
from qec.fit import eps_from_point

CYCLES = 1000
SHOTS = 10_000_000
LAMBDA = {"X": 8.0, "Z": 6.0}
EPS3 = 1e-3


def p_logical(eps: float, t: int) -> float:
    return (1 - (1 - 2 * eps) ** t) / 2


def rows_for(samples: int = 2) -> list[dict]:
    rows = []
    for basis, lam in LAMBDA.items():
        for s in range(samples):
            for d in repetition.DISTANCES:
                eps = EPS3 / lam ** ((d - 3) / 2)
                for cut in repetition.sample_cuts(d):
                    rows.append(
                        {
                            "path": f"code/{basis}/sample_{s:02d}",
                            "basis": basis,
                            "distance": d,
                            "start": cut.start,
                            "errors": round(p_logical(eps, CYCLES) * SHOTS),
                            "shots": SHOTS,
                            "cycles": CYCLES,
                            "seconds": 1.0,
                        }
                    )
    return rows


def test_three_cuts_per_distance_and_one_at_full_length():
    assert [len(repetition.sample_cuts(d)) for d in repetition.DISTANCES] == [3] * 13 + [1]
    assert all(
        c.start + c.distance <= repetition.FULL
        for d in repetition.DISTANCES
        for c in repetition.sample_cuts(d)
    )


def test_lambda_per_basis_and_their_mean():
    lam, per_basis = repetition.lambda_repetition(repetition.per_distance(rows_for()))
    assert per_basis["X"].value == pytest.approx(8.0, rel=0.01)
    assert per_basis["Z"].value == pytest.approx(6.0, rel=0.01)
    assert lam.value == pytest.approx(7.0, rel=0.01)
    assert lam.stderr == pytest.approx(1.0, rel=0.02)


def test_summary_bounds_where_no_error_was_seen():
    out = repetition.summary(rows_for())
    for basis in LAMBDA:
        b = out["bases"][basis]
        assert b["samples"] == 2 and b["cycles"] == CYCLES
        for d, v in b["by_distance"].items():
            if v["errors"] == 0:
                assert v["bound"] == pytest.approx(eps_from_point(1 / v["shots"], CYCLES))
                assert v["eps"][0] == 0
            else:
                assert v["bound"] is None
            assert len(v["cuts"]) == len(repetition.sample_cuts(int(d)))
    # ε3 = 1e-3 falls by 8 per step: by d29 a single failure in 6e7 shots would be far above it
    assert out["bases"]["X"]["by_distance"]["29"]["bound"] is not None


def test_over_time_is_one_row_per_sample_in_order():
    out = repetition.summary(rows_for(samples=3))
    rows = out["bases"]["Z"]["over_time"]
    assert [r[0] for r in rows] == [0, 1, 2]
    assert all(len(r) == 1 + len(repetition.DISTANCES) for r in rows)
    d5 = repetition.DISTANCES.index(5) + 1
    assert rows[0][d5] == 3 * round(p_logical(EPS3 / 6.0, CYCLES) * SHOTS)
