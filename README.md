# Quantum Error Correction

Google Quantum AI's surface code and repetition code experiments, decoded from their published raw
shots with an open decoder (PyMatching), to rebuild the curve of logical error against code
distance and compare it with the paper's figures.

Work in progress: see `docs/PLAN.md`.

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
