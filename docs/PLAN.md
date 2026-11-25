# Plan

**Status (2026-11-25):** phases 0 to 4 done for the 105-qubit archive; phase 5 (repetition code)
next. Libra's own predictions, fitted here, equal the supplement's Table S1 to every published digit
(`docs/PHASE0.md`). PyMatching ran on all 21 million shots with both of Google's priors, plain and
correlated: correlated with the RL prior gives ε7 = 0.221%, against 0.209% for Google's correlated
matching and 0.171% for Libra (`docs/RESULTS_105Q.md`). Both archives are downloaded and verified.

The pipeline decodes Google Quantum AI's published surface code and repetition code experiments with
an open decoder and rebuilds the curve of logical error against code distance. The paper's figures
are the test: a pipeline that reads the data wrong will not land near them.

---

## 1. Data

**Zenodo record 13273331**, "Data for 'Quantum error correction below the surface code
threshold'", Google Quantum AI, version 1.0.0, 2024-08-26, DOI `10.5281/zenodo.13273331`, licence
**CC BY 4.0**. Paper: arXiv `2408.13687`, Nature `10.1038/s41586-024-08449-y`.

| File | Size | md5 | Used in |
|---|---|---|---|
| `google_105Q_surface_code_d3_d5_d7.zip` | 5.7 GB | `21fa6ad35b395d838ebcdbc92e364a12` | Phases 0 to 4 |
| `google_72Q_repetition_code_d29.zip` | 65.0 GB | `12c2cc1e5a924c273342b2cb5654394d` | Phase 5 |
| `google_72Q_surface_code_d3_d5_set1.zip` | 30.2 GB | `7875d0fa37fab89e37cf5cd305114cef` | Not planned |
| `google_72Q_surface_code_d3_d5_set2.zip` | 11.6 GB | `cb331869b9fe7e95d6ec9c945d5278a6` | Not planned |

The 105Q archive holds 420 experiments of 50,000 shots, each with its circuits, detection events,
actual observable flips, and Google's own detector error models and predictions for five decoding
pathways (`docs/PHASE0.md`).

**(changed)** **Figures to land on:** ε7 = (1.71 ± 0.03) × 10⁻³ and Λ = 2.04 ± 0.02, the paper's
ensembled matching decoder (the archive's Libra pathway). The paper's headline, 0.143% ± 0.003%,
comes from a neural network decoder whose predictions are not in the archive; it is quoted on the
page as Google's figure, not reproduced.

## 2. Stack

Python 3.12 with uv. **Stim** for circuits, detector error models and shot data files;
**PyMatching** for minimum-weight perfect matching; NumPy; **PyArrow** for Parquet and **DuckDB** to
query it; pytest and ruff. No cloud dependency: every stage runs on one machine. A cloud run of phase
5 is an option, not a requirement.

All data lives under the directory named by `QEC_DATA_DIR` (`.env`, never committed):

```
$QEC_DATA_DIR/
  raw/        the zips as downloaded, never modified
  parquet/    detection events and observable flips, partitioned
  decoded/    predictions per shard, with a manifest
  results/    fits, as JSON
```

## 3. Layout

```
src/qec/
  download.py   fetch a record file, resume, verify md5
  catalog.py    list an archive's experiments and their parameters, from the README and paths
  ingest.py     shot data files to Parquet, streamed out of the zip
  decode.py     build a matcher per experiment, decode shards in parallel
  fit.py        logical error per round, error per cycle, Λ
  checks.py     every invariant in section 5, each a named function
  export.py     run the checks, write the page's JSON only if all hold
  __main__.py   python -m qec <stage>
tests/
docs/
  PLAN.md  PHASE0.md  and one note per phase that finds something
```

## 4. Stages

**download.** HTTP range requests so an interrupted 65 GB download resumes. md5 is checked against
section 1 before anything reads the file; a mismatch deletes nothing and stops.

**catalog.** One row per experiment: archive, patch, distance, basis, rounds, shot count, and the
decoding pathways it has. Built from each experiment's `metadata.json` and its path
(`<patch>/<basis>/r<rounds>/`). Every later stage iterates
over the catalog, never over a directory listing.

**ingest.** Reads shot data with `stim.read_shot_data_file` in the archive's format, streamed from
the zip member, never unpacking the archive to disk: 65 GB raw plus 65 GB unpacked does not fit the
disk budget. Writes Parquet partitioned by archive, distance, basis and rounds, detection events kept
bit-packed per shot. Row count per partition must equal the catalog's shot count.

**decode.** Google's predictions are read as they are, as decoders to compare against. PyMatching
is run once per experiment and prior (`si1000` and `rl_optimized`, from Google's own
`error_model.dem`): one `pymatching.Matching` per experiment and prior, then
`decode_batch` over shards of a fixed number of shots, across a process pool. Each shard writes its
predictions bit-packed with their sha256 to a manifest, so a rerun skips finished shards and a repeat
of any shard can be compared byte for byte. Throughput (shots per second per process) is recorded per
shard.

**fit.** A logical error is a prediction that differs from the observed observable flip. Per
distance, the logical fidelity `1 - 2 P_L(r)` is fitted against rounds `r` as `(1 - 2 ε)^r`, which
gives the error per cycle `ε_d`. Λ is fitted over `ε_3, ε_5, ε_7` as the factor between consecutive
distances. The exact fitting procedure follows the paper's methods section, read in phase 0, so the
figure compared is the same quantity the paper reports.

**export.** Runs section 5, then writes the aggregates and a handful of sample shots (with the
matching chosen for each) as JSON. Nothing is written if a check fails.

## 5. Checks

| Check | Holds when |
|---|---|
| `archive_md5` | Every archive used has section 1's md5 |
| `ingest_counts` | Parquet rows per partition equal the catalog's shot count |
| `decode_complete` | Every shard in the manifest exists and its sha256 matches the file |
| `decode_deterministic` | A sample of shards, decoded again, is identical byte for byte |
| `lambda_above_one` | Error per cycle falls with distance. If not, something upstream is wrong, whatever the paper says |
| `paper_libra` | Libra's predictions, fitted here, give ε7 and Λ within the paper's stated uncertainty |
| `predictions_match_shots` | Every predictions file has exactly one bit per shot of its experiment |
| `synthetic_recovery` | **(changed)** On circuits generated by Stim, Λ is above 1 below threshold and below 1 above it. A known Λ does not exist for a noise level, so the crossing is what is checked |

## 6. What "reproduce" means

**(changed)** Two levels, neither with a tolerance chosen by this project:

1. **The analysis.** The fit run on Libra's own predictions gives the paper's ε7 and Λ for that
   decoder within their stated uncertainty (`paper_libra`). A miss means this pipeline reads or fits
   the data wrong.
2. **The open decoder.** PyMatching on the same shots with the same priors, measured against
   Google's correlated matching, Harmony and Libra. The gap is a result, reported as measured.

The repetition code was decoded in the paper with plain matching, so there PyMatching should land on
the paper's Λ = 8.4 ± 0.1 directly.

## 7. Phases

| Phase | Work | Done when |
|---|---|---|
| 0 | Download the 5.7 GB archive, verify md5, read its README and the paper's methods | Done 2026-11-24: `docs/PHASE0.md` |
| 1 | `synthetic_recovery`: Stim-generated rotated surface code at d3/d5/d7, sampled, decoded and fitted by the pipeline | Done 2026-11-24: Λ above 1 below threshold and below 1 above it, each by more than 3 standard errors (`tests/test_synthetic.py`) |
| 2 | **(changed)** Catalog of both archives as Parquet, and Google's predictions scored. Shots are not copied to Parquet: the decoder reads them packed straight from the zip, and `packed_b8` refuses any file whose size is not shots × bytes per shot | Done 2026-11-25 |
| 3 | Decode the 105Q archive with PyMatching, both priors, plain and correlated, across processes | Done 2026-11-25: 1,680 decodes, 24 min on 15 processes, 12 random tasks redecoded identically |
| 4 | Fit `ε_d` and Λ for every pathway, Google's and PyMatching's | Done 2026-11-25: `paper_libra` holds (`tests/test_archive_105q.py`), Λ above 1 for all nine pathways |
| 5 | Repetition code archive, 65 GB (verified 2026-11-25): sub-codes of d5 to d29 cut from the d29 chain, as the paper did, decoded sample by sample out of the zip | Λ within the paper's 8.4 ± 0.1, and the floor near 10⁻¹⁰ seen or its absence explained |
| 6 | Export, README with results | All section 5 checks hold and the JSON is written |

Long runs are started detached from the terminal, so a closed session does not kill them, and each
stage resumes from its manifest.

## 8. Credit

Every artefact built from the data credits Google Quantum AI and cites the record's DOI, as CC BY
4.0 requires.
