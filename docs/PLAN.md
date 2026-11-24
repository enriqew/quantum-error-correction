# Plan

**Status (2026-11-24):** nothing built, nothing downloaded. Phase 0 is next. Decisions that change
this plan get marked **(changed)** with their date.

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

The record describes its contents only as "See README at the root of each zip archive". What the
archives hold (formats, circuits, detector error models, shot counts, the paper's own decoder
predictions) is phase 0's first finding, recorded in `docs/PHASE0.md`.

**Headline to land near:** 0.143% ± 0.003% logical error per cycle for the distance-7 code.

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

**catalog.** One row per experiment: archive, path, distance, basis, rounds, shot count, and which
files it has (circuit, detector error model, detection events, observable flips). Built from the
archive's own README and folder names, whose scheme phase 0 documents. Every later stage iterates
over the catalog, never over a directory listing.

**ingest.** Reads shot data with `stim.read_shot_data_file` in the archive's format, streamed from
the zip member, never unpacking the archive to disk: 65 GB raw plus 65 GB unpacked does not fit the
disk budget. Writes Parquet partitioned by archive, distance, basis and rounds, detection events kept
bit-packed per shot. Row count per partition must equal the catalog's shot count.

**decode.** One `pymatching.Matching` per experiment, built from its detector error model, then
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
| `lambda_above_one` | Error per cycle falls with distance. If not, something upstream is wrong, whatever the tolerance |
| `paper_tolerance` | `ε_d` and Λ fall within the tolerance written in `docs/PHASE0.md` before decoding |
| `synthetic_recovery` | On circuits generated by Stim at a known noise level, the pipeline recovers Λ within its sampling error |

## 6. What "reproduce" means

The paper's best figures come from its own decoders (a neural network and an ensemble of matching
decoders), which are not public. Plain matching should do somewhat worse. Phase 0 decides, before
any real decoding, which target applies:

1. The paper or its supplement reports a plain matching baseline: that figure, tight tolerance.
2. It does not: Λ above 1 and `ε_7` within a stated margin of 0.143%, with the gap to the paper's
   decoder reported as a result rather than hidden.

If the archive has no detector error models, matching weights are estimated from the data's own
detection-event correlations (phase 2b). That is the largest risk in this plan.

## 7. Phases

| Phase | Work | Done when |
|---|---|---|
| 0 | Download the 5.7 GB archive, verify md5, read its README and the paper's methods | `docs/PHASE0.md`: archive contents, catalog scheme, fit procedure, target and tolerance |
| 1 | `synthetic_recovery`: Stim-generated rotated surface code at d3/d5/d7, sampled, decoded and fitted by the pipeline | Λ recovered within sampling error. Can run before phase 0's download finishes |
| 2 | Catalog and ingest of the 105Q archive | `ingest_counts` holds |
| 2b | Only without detector error models: estimate them from correlations | Λ above 1 on d3 and d5 |
| 3 | Decode the 105Q archive across processes | `decode_complete` and `decode_deterministic` hold; wall time and throughput recorded |
| 4 | Fit `ε_d` and Λ | `lambda_above_one` and `paper_tolerance` hold |
| 5 | Repetition code archive, 65 GB: download, stream ingest, decode to distance 29 | Logical error falls with distance until the floor the paper reports, if it does |
| 6 | Export, README with results | All section 5 checks hold and the JSON is written |

Long runs are started detached from the terminal, so a closed session does not kill them, and each
stage resumes from its manifest.

## 8. Credit

Every artefact built from the data credits Google Quantum AI and cites the record's DOI, as CC BY
4.0 requires.
