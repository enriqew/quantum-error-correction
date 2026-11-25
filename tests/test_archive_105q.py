"""Against Google's 105-qubit archive, when it is present under QEC_DATA_DIR.

The supplement's Table S1 gives, for Libra (the paper's ensembled matching synthesis decoder):
ε3 = (7.12 ± 0.06), ε5 = (3.49 ± 0.04), ε7 = (1.71 ± 0.03) × 10⁻³, and the main text Λ = 2.04 ±
0.02. Libra's own predictions, scored and fitted here, must give those within their uncertainty:
this checks the reading of the archive and the analysis, not any decoder of this project.
"""

import pytest

from qec import analysis, catalog
from qec.config import ARCHIVE_105Q, raw_archive

LIBRA = "libra_decoder_with_rl_optimized_prior"
PAPER = {3: (7.12e-3, 0.06e-3), 5: (3.49e-3, 0.04e-3), 7: (1.71e-3, 0.03e-3)}
archive = raw_archive(ARCHIVE_105Q)
pytestmark = pytest.mark.skipif(archive is None, reason="105Q archive not under QEC_DATA_DIR/raw")


@pytest.fixture(scope="module")
def tables():
    return catalog.build(archive)


def test_archive_has_420_experiments_of_50000_shots(tables):
    cat, _ = tables
    assert cat.num_rows == 420
    assert set(cat.column("shots").to_pylist()) == {50_000}


def test_libra_matches_table_s1(tables):
    eps = analysis.per_distance(*tables)[LIBRA]
    for d, (value, err) in PAPER.items():
        assert eps[d].value == pytest.approx(value, abs=err), f"d{d}"


def test_libra_lambda_matches_the_paper(tables):
    lam = analysis.lambdas(analysis.per_distance(*tables))[LIBRA]
    assert lam.value == pytest.approx(2.04, abs=0.02)
