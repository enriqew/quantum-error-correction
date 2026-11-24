"""Against Google's 105-qubit archive, when it is present under QEC_DATA_DIR.

The paper (section II) gives ε7 = (1.71 ± 0.03) × 10⁻³ for its ensembled matching decoder, the
archive's Libra pathway. Fitting Libra's own predictions here must land on it: this checks the
reading of the archive and the fit, not any decoder of this project.
"""

import numpy as np
import pytest

from qec.config import ARCHIVE_105Q, raw_archive
from qec.decode import logical_errors
from qec.experiment import Source
from qec.fit import fit_eps

LIBRA = "libra_decoder_with_rl_optimized_prior"
archive = raw_archive(ARCHIVE_105Q)
pytestmark = pytest.mark.skipif(archive is None, reason="105Q archive not under QEC_DATA_DIR/raw")


@pytest.fixture(scope="module")
def source():
    return Source(archive)


def test_archive_has_420_experiments_of_50000_shots(source):
    exps = source.experiments()
    assert len(exps) == 420
    assert {e.shots for e in exps} == {50_000}


def test_libra_distance_7_matches_the_paper(source):
    per_basis = []
    for basis in ("X", "Z"):
        rows = sorted(
            (e.rounds, logical_errors(e.obs_flips_actual(), e.obs_flips_predicted(LIBRA)), e.shots)
            for e in source.experiments()
            if e.patch == "d7_at_q6_7" and e.basis == basis and e.has_predictions(LIBRA)
        )
        per_basis.append(fit_eps(*zip(*rows)).value)
    assert np.mean(per_basis) == pytest.approx(1.71e-3, abs=0.03e-3)
