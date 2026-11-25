"""Phase 1: the pipeline on Stim-generated surface codes, before it touches Google's data.

Below the threshold (about 1% for this noise model and matching) a larger code must fail less
per cycle, so Λ > 1; above it, the larger code fails more, so Λ < 1. A pipeline that misreads
detection events, mixes up shots or fits the wrong quantity loses that crossing.
"""

from collections import defaultdict

import numpy as np
import pytest
import stim

from qec.decode import decode, logical_errors, write
from qec.experiment import Source, unpack_b8
from qec.fit import fit_eps, fit_lambda
from qec.synthetic import PRIOR, write_sweep

DISTANCES = [3, 5, 7]
ROUNDS = [5, 10, 15, 20]
SHOTS = 20_000


def lambda_at(tmp_path, p):
    write_sweep(tmp_path, DISTANCES, ROUNDS, p, SHOTS, seed=11)
    by_d = defaultdict(list)
    for exp in Source(tmp_path).experiments():
        k = logical_errors(exp.obs_flips_actual(), decode(exp, PRIOR).flips(exp.shots))
        by_d[exp.distance].append((exp.rounds, k, exp.shots))
    fits = {d: fit_eps(*zip(*sorted(rows))) for d, rows in by_d.items()}
    d = sorted(fits)
    return fit_lambda(d, [fits[x].value for x in d], [fits[x].stderr for x in d])


def test_below_threshold_bigger_codes_fail_less(tmp_path):
    lam = lambda_at(tmp_path, 0.002)
    assert lam.value - 3 * lam.stderr > 1


def test_above_threshold_bigger_codes_fail_more(tmp_path):
    lam = lambda_at(tmp_path, 0.015)
    assert lam.value + 3 * lam.stderr < 1


def test_b8_reading_matches_stim(tmp_path):
    write_sweep(tmp_path, [3], [5], 0.005, 1_000, seed=3)
    exp = Source(tmp_path).experiments()[0]
    path = tmp_path / exp.path / "detection_events.b8"
    n = exp.circuit.num_detectors
    ours = unpack_b8(path.read_bytes(), exp.shots, n)
    theirs = stim.read_shot_data_file(path=str(path), format="b8", num_detectors=n)
    assert np.array_equal(ours, theirs)


def test_decoding_is_deterministic_and_stored_byte_for_byte(tmp_path):
    write_sweep(tmp_path, [5], [10], 0.004, 5_000, seed=5)
    exp = Source(tmp_path).experiments()[0]
    a, b = decode(exp, PRIOR), decode(exp, PRIOR)
    assert a.sha256 == b.sha256
    out = write(a, exp, tmp_path / "decoded")
    assert (out / "obs_flips_predicted.b8").read_bytes() == a.predictions.tobytes()


def test_correlated_matching_does_not_do_worse(tmp_path):
    write_sweep(tmp_path, [5], [10], 0.004, 20_000, seed=9)
    exp = Source(tmp_path).experiments()[0]
    actual = exp.obs_flips_actual()
    plain = logical_errors(actual, decode(exp, PRIOR).flips(exp.shots))
    corr = logical_errors(actual, decode(exp, PRIOR, correlated=True).flips(exp.shots))
    # Same shots, so the difference is the decoder, not sampling. Allow a little noise either way.
    assert corr <= plain * 1.05


def test_rejects_a_truncated_file():
    with pytest.raises(ValueError):
        unpack_b8(b"\x00" * 7, shots=4, bits=12)


def test_catalog_has_one_row_per_experiment_and_scores_stored_predictions(tmp_path):
    from qec import catalog

    write_sweep(tmp_path / "arch", [3], [5, 10], 0.004, 2_000, seed=13)
    src = Source(tmp_path / "arch")
    exp = src.experiments()[0]
    decoded = decode(exp, PRIOR)
    stored = tmp_path / "arch" / exp.path / "decoding_results" / decoded.pathway
    stored.mkdir(parents=True)
    (stored / "obs_flips_predicted.b8").write_bytes(decoded.predictions.tobytes())
    cat, err = catalog.build(tmp_path / "arch")
    assert cat.num_rows == 2
    assert set(cat.column("shots").to_pylist()) == {2_000}
    assert err.num_rows == 1 and err.column("pathway")[0].as_py() == "pymatching_with_true_prior"
