"""Against Google's repetition code archive, when it is present under QEC_DATA_DIR.

Cutting the whole chain must give back the archive's own detection events and observable flips,
bit for bit: the cut, the recomputation from raw measurements and the choice of observable qubit
are then the same as Google's.
"""

import numpy as np
import pytest

from qec import subcode
from qec.config import ARCHIVE_REPETITION, raw_archive
from qec.experiment import Source

archive = raw_archive(ARCHIVE_REPETITION)
pytestmark = pytest.mark.skipif(
    archive is None, reason="repetition archive not under QEC_DATA_DIR/raw"
)


@pytest.fixture(scope="module")
def sample():
    return next(e for e in Source(archive).experiments() if e.path.endswith("Z/sample_01"))


def test_whole_chain_cut_reproduces_the_archive(sample):
    order = subcode.chain(sample)
    whole = subcode.cut_circuit(sample.circuit, order, subcode.Cut(29, 0))
    dets, flips = subcode.detection_events(sample, whole)
    assert np.array_equal(dets, sample.detection_events())
    assert np.array_equal(flips, sample.obs_flips_actual())


@pytest.mark.parametrize("d", [3, 5, 11, 27])
def test_cut_has_the_detectors_of_a_distance_d_code(sample, d):
    order = subcode.chain(sample)
    for cut in (subcode.Cut(d, 0), subcode.Cut(d, 29 - d)):
        sub = subcode.cut_circuit(sample.circuit, order, cut)
        assert sub.num_detectors == (d - 1) * 1001 + (d - 1)


def test_column_selection_and_one_pass_observables_equal_a_recomputed_cut(sample):
    order = subcode.chain(sample)
    cut = subcode.Cut(7, 11)
    sub = subcode.cut_circuit(sample.circuit, order, cut)
    dets, flips = subcode.detection_events(sample, sub)
    cols = subcode.cut_detector_indices(sample.circuit, order, cut)
    fast = subcode.select_detectors(sample.detection_events(), cols, sample.circuit.num_detectors)
    assert np.array_equal(fast, dets)
    all_flips = subcode.data_qubit_flips(sample)
    assert np.array_equal(all_flips[:, cut.start + cut.distance - 1], flips)
    assert np.array_equal(all_flips[:, -1], sample.obs_flips_actual())
