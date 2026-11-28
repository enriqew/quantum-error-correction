# Quantum Error Correction

Google Quantum AI's surface code and repetition code experiments, decoded from their published raw
shots with an open decoder (PyMatching), to rebuild the curve of logical error against code
distance and compare it with the paper's figures.

The plan, the checks and the status of each phase are in `docs/PLAN.md`.

## Results

**Surface code, 105-qubit Willow, distances 3, 5 and 7.** Scored and fitted with the paper's
procedure (a weighted line on the logarithm of the logical fidelity, its uncertainty widened by the
residuals), Libra's own predictions give the supplement's Table S1 to every published digit:

| | ε3 (× 10⁻³) | ε5 | ε7 | Λ |
|---|---|---|---|---|
| Table S1 | 7.12 ± 0.06 | 3.49 ± 0.04 | 1.71 ± 0.03 | 2.04 ± 0.02 |
| This pipeline | 7.116 ± 0.063 | 3.494 ± 0.040 | 1.711 ± 0.034 | 2.038 ± 0.020 |

PyMatching decoded all 21 million shots with each of Google's two error models, plain and
correlated. With the RL optimized model, correlated PyMatching gives ε7 = 0.221%, against 0.209%
for Google's correlated matching on the same model; plain PyMatching gives 0.425% and Λ = 1.52.
Every decoder is below threshold. The paper's headline, ε7 = 0.143%, comes from a neural network
decoder whose predictions are not in the archive, so it is not reproduced here. Every decoder and
model: `docs/RESULTS_105Q.md`.

**Repetition code, distance 29.** Codes of distance 3 to 29 are cut out of the 29-qubit chain,
three cuts per distance, and decoded with PyMatching: 8,000 decodes, 199 hours of CPU. Cutting the
whole chain gives back the archive's detection events and logical flips bit for bit. Λ over
distances 5 to 11 comes out at 7.63 ± 0.21 (X 7.84, Z 7.42), below the paper's 8.4 ± 0.1 (X 8.27,
Z 8.55). The error model, the choice of cuts and device drift were tested and ruled out
(`docs/REPETITION_LAMBDA.md`); what remains is Google's decoder, whose predictions ship for the full
chain only. The floor the paper reports is there: from distance 21 to 29 the X basis fails a
handful of times in 30 million shots, around 10⁻¹⁰ per cycle.

## Running it

Python 3.12 with [uv](https://docs.astral.sh/uv/). The data directory is set with `QEC_DATA_DIR`,
in the environment or in a `.env` file at the repository root, and the two archives go in its
`raw/` folder as Zenodo serves them; they are read straight from the zips and never unpacked.

| Archive | Size | md5 |
|---|---|---|
| `google_105Q_surface_code_d3_d5_d7.zip` | 5.7 GB | `21fa6ad35b395d838ebcdbc92e364a12` |
| `google_72Q_repetition_code_d29.zip` | 65.0 GB | `12c2cc1e5a924c273342b2cb5654394d` |

```bash
uv sync
uv run python -m qec catalog google_105Q_surface_code_d3_d5_d7.zip    # experiments, Google's predictions scored
uv run python -m qec decode google_105Q_surface_code_d3_d5_d7.zip     # PyMatching, 1,680 decodes
uv run python -m qec repetition google_72Q_repetition_code_d29.zip    # 8,000 cuts of the d29 chain
uv run python -m qec export                                            # checks, then the page's JSON
uv run pytest
```

`decode` and `repetition` take `--workers` (default: every core but one), write each result as it
finishes and skip finished ones when run again, so an interrupted run resumes. `export` runs every
check in `docs/PLAN.md` and writes nothing if one fails. The tests that read the archives are
skipped when they are not under `QEC_DATA_DIR/raw`.

## Data

Google Quantum AI, "Data for 'Quantum error correction below the surface code threshold'",
Zenodo, [10.5281/zenodo.13273331](https://doi.org/10.5281/zenodo.13273331), CC BY 4.0. The
experiment, the hardware and the data are Google's.
