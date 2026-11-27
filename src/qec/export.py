"""The page's data: run every check, and write the JSON only if all of them hold.

`python -m qec export` writes to `<QEC_DATA_DIR>/export/`:

  manifest.json    archives by md5, credits, the commit, every file's sha256
  threshold.json   ε per distance and Λ for every decoder, and the decay behind each fit
  shots.json       three real distance-7 shots for drawing
  decoding.json    the run: tasks, wall time, CPU, throughput per decoder
  repetition.json  the 72-qubit repetition code: ε per distance cut from the d29 chain, Λ, the run
  checks.json      every check with its result

Every file carries `schema_version`; the page refuses a version it does not know. Nothing is
written when a check fails: the checks are printed and the command exits non-zero.
"""

from __future__ import annotations

import hashlib
import json
import random
import subprocess
import tempfile
from collections import defaultdict
from datetime import datetime
from pathlib import Path

import pyarrow as pa

from qec import analysis, catalog, repetition, shots, subcode
from qec.config import ARCHIVE_105Q, ARCHIVE_REPETITION
from qec.decode import decode
from qec.experiment import Source
from qec.synthetic import threshold_lambdas

SCHEMA_VERSION = 1

ARCHIVE_MD5 = {
    "google_105Q_surface_code_d3_d5_d7.zip": "21fa6ad35b395d838ebcdbc92e364a12",
    "google_72Q_repetition_code_d29.zip": "12c2cc1e5a924c273342b2cb5654394d",
}

# The supplement's Table S1 and the main text, for the 105-qubit processor.
PAPER = {
    "libra_decoder_with_rl_optimized_prior": {
        "eps": {3: (7.12e-3, 0.06e-3), 5: (3.49e-3, 0.04e-3), 7: (1.71e-3, 0.03e-3)},
        "lambda": (2.04, 0.02),
    },
    "neural_network": {
        "eps": {3: (6.50e-3, 0.06e-3), 5: (3.03e-3, 0.03e-3), 7: (1.43e-3, 0.03e-3)},
        "lambda": (2.14, 0.02),
    },
}

# Section IV of the paper and its supplement, for the repetition code. Quoted, not checked: the
# page reports this pipeline's Λ beside them.
PAPER_REPETITION = {"lambda": (8.4, 0.1), "lambda_x": (8.27, 0.02), "lambda_z": (8.55, 0.02)}
REPETITION_SAMPLES = 200
REPETITION_ROWS = len(repetition.DISTANCES[:-1]) * 3 + 1  # three cuts per distance, one at d29

DECODERS = {
    "libra_decoder_with_rl_optimized_prior": ("Libra", "google", "RL optimized"),
    "harmony_decoder_with_rl_optimized_prior": ("Harmony", "google", "RL optimized"),
    "harmony_decoder_with_si1000_prior": ("Harmony", "google", "SI1000"),
    "correlated_matching_decoder_with_rl_optimized_prior": (
        "Correlated matching",
        "google",
        "RL optimized",
    ),
    "correlated_matching_decoder_with_si1000_prior": ("Correlated matching", "google", "SI1000"),
    "pymatching_correlated_with_rl_optimized_prior": (
        "PyMatching, correlated",
        "pymatching",
        "RL optimized",
    ),
    "pymatching_correlated_with_si1000_prior": ("PyMatching, correlated", "pymatching", "SI1000"),
    "pymatching_with_rl_optimized_prior": ("PyMatching", "pymatching", "RL optimized"),
    "pymatching_with_si1000_prior": ("PyMatching", "pymatching", "SI1000"),
}

CREDITS = [
    (
        "Data: Google Quantum AI, \"Data for 'Quantum error correction below the surface code "
        "threshold'\", Zenodo, doi:10.5281/zenodo.13273331, CC BY 4.0."
    ),
]


def md5(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 24), b""):
            h.update(block)
    return h.hexdigest()


def _commit() -> str:
    out = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=True)
    dirty = subprocess.run(
        ["git", "status", "--porcelain"], capture_output=True, text=True, check=True
    ).stdout
    return out.stdout.strip() + ("-dirty" if dirty.strip() else "")


class Checks:
    def __init__(self):
        self.rows: list[dict] = []

    def add(self, name: str, ok: bool, detail: str):
        self.rows.append({"name": name, "status": "ok" if ok else "FAIL", "detail": detail})

    @property
    def ok(self) -> bool:
        return all(r["status"] == "ok" for r in self.rows)


def _errors_table(cat: pa.Table, google: pa.Table, pm: pa.Table) -> pa.Table:
    archive = cat.column("archive")[0].as_py()
    pmp = pm.select(["path", "pathway", "errors", "shots"]).append_column(
        "archive", pa.array([archive] * pm.num_rows)
    )
    return pa.concat_tables([google, pmp.select(google.column_names).cast(google.schema)])


def _decay(cat: pa.Table, errors: pa.Table) -> dict:
    """Mean logical error probability per distance, basis and round count, for every decoder."""
    meta = {r["path"]: r for r in cat.to_pylist()}
    acc: dict[tuple, list[float]] = defaultdict(list)
    for r in errors.to_pylist():
        m = meta[r["path"]]
        acc[(r["pathway"], m["distance"], m["basis"], m["rounds"])].append(r["errors"] / r["shots"])
    out: dict = defaultdict(lambda: defaultdict(dict))
    for (pw, d, b, t), ps in sorted(acc.items()):
        out[pw][str(d)].setdefault(b, []).append([t, sum(ps) / len(ps)])
    return {pw: dict(v) for pw, v in out.items()}


def _repetition(data_dir: Path, checks: Checks, rng: random.Random) -> tuple[dict, dict]:
    """The repetition code's checks, and its file and manifest entry."""
    raw = data_dir / "raw" / ARCHIVE_REPETITION
    decoded = data_dir / "decoded" / raw.stem

    got = md5(raw)
    checks.add("repetition_md5", got == ARCHIVE_MD5[raw.name], f"{raw.name}: {got}")

    experiments = {e.path: e for e in Source(raw).experiments()}
    rows, bad, short = [], [], []
    for path in sorted(experiments):
        f = decoded / path / "cuts.json"
        mine = json.loads(f.read_text()) if f.is_file() else []
        if len(mine) != REPETITION_ROWS:
            short.append(path)
        for r in mine:
            name = subcode.Cut(r["distance"], r["start"]).name
            data = (decoded / path / f"{name}.b8").read_bytes()
            if hashlib.sha256(data).hexdigest() != r["sha256"] or len(data) != r["shots"]:
                bad.append(f"{path} {name}")
        rows += mine
    checks.add(
        "repetition_complete",
        len(experiments) == REPETITION_SAMPLES and not short and not bad,
        f"{len(experiments) - len(short)} of {REPETITION_SAMPLES} samples with all {REPETITION_ROWS} "
        f"cuts, {len(bad)} cuts with a file that does not match its sha256 or its shot count",
    )

    done = sorted(set(experiments) - set(short))
    sample = experiments[rng.choice(done)]
    order = subcode.chain(sample)
    dets = sample.detection_events()
    whole = subcode.cut_circuit(sample.circuit, order, subcode.Cut(repetition.FULL, 0))
    again, flips = subcode.detection_events(sample, whole)
    same_chain = bool((again == dets).all() and (flips == sample.obs_flips_actual()).all())
    checks.add(
        "repetition_whole_chain",
        same_chain,
        f"{sample.path}: the whole chain cut and recomputed from raw measurements "
        + ("equals" if same_chain else "differs from")
        + " the archive's detection events and observable flips",
    )

    d = rng.choice(repetition.DISTANCES)
    cut = rng.choice(repetition.sample_cuts(d))
    stored = next(
        r
        for r in rows
        if r["path"] == sample.path and (r["distance"], r["start"]) == (d, cut.start)
    )
    pred = repetition.decode_cut(sample, order, repetition.noisy_circuit(sample), dets, cut)
    checks.add(
        "repetition_deterministic",
        hashlib.sha256(pred).hexdigest() == stored["sha256"],
        f"{sample.path} {cut.name} decoded again: "
        + ("identical" if hashlib.sha256(pred).hexdigest() == stored["sha256"] else "different"),
    )

    summary = repetition.summary(rows)
    lams = {b: summary["bases"][b]["lambda"] for b in summary["bases"]}
    checks.add(
        "repetition_lambda_above_one",
        all(v - 3 * e > 1 for v, e in lams.values()),
        ", ".join(f"Λ{b.lower()} {v:.2f} ± {e:.2f}" for b, (v, e) in sorted(lams.items()))
        + f" over d = {', '.join(map(str, repetition.LAMBDA_DISTANCES))}",
    )

    google = defaultdict(lambda: [0, 0])
    for e in experiments.values():
        pw = e.pathways()[0]
        google[e.basis][0] += int((e.obs_flips_predicted(pw) != e.obs_flips_actual()).sum())
        google[e.basis][1] += e.shots
    full = str(repetition.FULL)
    body = {
        "schema_version": SCHEMA_VERSION,
        **summary,
        "full_chain": {
            b: {
                "pymatching": [
                    summary["bases"][b]["by_distance"][full]["errors"],
                    summary["bases"][b]["by_distance"][full]["shots"],
                ],
                "google_mwpm": google[b],
            }
            for b in sorted(google)
        },
        "cpu_seconds": round(sum(r["seconds"] for r in rows), 1),
        "decodes": len(rows),
        "paper": {k: list(v) for k, v in PAPER_REPETITION.items()},
    }
    return body, {raw.name: {"bytes": raw.stat().st_size, "md5": got}}


def build(data_dir: Path, recheck: int = 6) -> tuple[Checks, dict[str, dict]]:
    checks = Checks()
    raw = data_dir / "raw" / ARCHIVE_105Q
    decoded = data_dir / "decoded" / raw.stem

    got = md5(raw)
    checks.add("archive_md5", got == ARCHIVE_MD5[raw.name], f"{raw.name}: {got}")

    cat, google = catalog.build(raw)
    counts = {r["path"]: r["shots"] for r in cat.to_pylist()}
    checks.add(
        "ingest_counts",
        cat.num_rows == 420 and set(counts.values()) == {50_000},
        f"{cat.num_rows} experiments, shots per experiment {sorted(set(counts.values()))}",
    )

    results = [json.loads(p.read_text()) for p in sorted(decoded.rglob("result.json"))]
    bad = []
    for r in results:
        pred = decoded / r["path"] / r["pathway"] / "obs_flips_predicted.b8"
        data = pred.read_bytes()
        if hashlib.sha256(data).hexdigest() != r["sha256"] or len(data) != counts[r["path"]]:
            bad.append(f"{r['path']} {r['pathway']}")
    checks.add(
        "decode_complete",
        len(results) == 420 * 4 and not bad,
        f"{len(results)} of {420 * 4} decodes, {len(bad)} with a file that does not match its sha256 "
        "or its shot count",
    )

    rng = random.Random(20261125)
    sample = rng.sample(results, recheck)
    experiments = {e.path: e for e in Source(raw).experiments()}
    same = 0
    for r in sample:
        prior = "correlated_matching_decoder_with_" + r["pathway"].split("_with_")[1]
        again = decode(
            experiments[r["path"]], prior, r["pathway"].startswith("pymatching_correlated")
        )
        same += again.sha256 == r["sha256"]
    checks.add(
        "decode_deterministic", same == recheck, f"{same} of {recheck} random decodes identical"
    )

    pm = pa.Table.from_pylist(results)
    errors = _errors_table(cat, google, pm)
    eps = analysis.per_distance(cat, errors)
    lams = analysis.lambdas(eps)

    libra = "libra_decoder_with_rl_optimized_prior"
    paper = PAPER[libra]
    within = [abs(eps[libra][d].value - v) <= e for d, (v, e) in paper["eps"].items()]
    within.append(abs(lams[libra].value - paper["lambda"][0]) <= paper["lambda"][1])
    checks.add(
        "paper_libra",
        all(within),
        "Libra fitted here: "
        + ", ".join(f"ε{d} {eps[libra][d].value * 1e3:.3f}e-3" for d in (3, 5, 7))
        + f", Λ {lams[libra].value:.3f}; Table S1 7.12, 3.49, 1.71e-3, Λ 2.04",
    )
    weakest = min(lams, key=lambda p: (lams[p].value - 1) / lams[p].stderr)
    checks.add(
        "lambda_above_one",
        all(lam.value - 3 * lam.stderr > 1 for lam in lams.values()),
        f"all {len(lams)} decoders; weakest {weakest} at {(lams[weakest].value - 1) / lams[weakest].stderr:.0f} "
        "standard errors above 1",
    )
    with tempfile.TemporaryDirectory() as tmp:
        syn = threshold_lambdas(Path(tmp))
    below, above = syn[0.002], syn[0.015]
    checks.add(
        "synthetic_recovery",
        below.value - 3 * below.stderr > 1 and above.value + 3 * above.stderr < 1,
        f"Stim codes: Λ {below.value:.2f} ± {below.stderr:.2f} at p = 0.002, "
        f"{above.value:.3f} ± {above.stderr:.3f} at p = 0.015",
    )

    def est(e):
        return [e.value, e.stderr]

    threshold = {
        "schema_version": SCHEMA_VERSION,
        "distances": [3, 5, 7],
        "rounds_fitted": sorted({r["rounds"] for r in cat.to_pylist()} - analysis.EXCLUDED_ROUNDS),
        "decoders": [
            {
                "pathway": pw,
                "label": DECODERS[pw][0],
                "by": DECODERS[pw][1],
                "prior": DECODERS[pw][2],
                "eps": {str(d): est(eps[pw][d]) for d in (3, 5, 7)},
                "lambda": est(lams[pw]),
            }
            for pw in sorted(eps, key=lambda p: eps[p][7].value)
        ],
        "paper": {
            k: {"eps": {str(d): list(v) for d, v in p["eps"].items()}, "lambda": list(p["lambda"])}
            for k, p in PAPER.items()
        },
        "decay": _decay(cat, errors),
    }

    rep, rep_archive = _repetition(data_dir, checks, rng)

    d7 = next(
        e
        for e in experiments.values()
        if e.patch == "d7_at_q6_7" and e.basis == "X" and e.rounds == 10
    )
    shots_file = {"schema_version": SCHEMA_VERSION, **shots.build(d7, decoded)}

    log = (data_dir / "decoded" / f"{raw.stem}.log").read_text().splitlines()
    starts = [ln for ln in log if " start " in ln and "1680 tasks" in ln]
    start = datetime.fromisoformat(starts[-1].split()[0])
    done = datetime.fromisoformat([ln for ln in log if ln.endswith(" done")][-1].split()[0])
    det = {r["path"]: r["detectors"] for r in cat.to_pylist()}
    by_pw = defaultdict(lambda: {"shots": 0, "seconds": 0.0})
    for r in results:
        by_pw[r["pathway"]]["shots"] += r["shots"]
        by_pw[r["pathway"]]["seconds"] += r["seconds"]
    decoding = {
        "schema_version": SCHEMA_VERSION,
        "tasks": len(results),
        "workers": int(starts[-1].split(",")[1].split()[0]),
        "wall_seconds": (done - start).total_seconds(),
        "cpu_seconds": round(sum(r["seconds"] for r in results), 1),
        "shots": sum(counts.values()),
        "pathways": {
            pw: {
                "shots_per_second": v["shots"] / v["seconds"],
                "cpu_seconds": round(v["seconds"], 1),
            }
            for pw, v in by_pw.items()
        },
        "tasks_by_size": [
            [det[r["path"]], r["pathway"], r["seconds"]]
            for r in results
            if r["pathway"].endswith("rl_optimized_prior")
        ],
    }

    manifest = {
        "schema_version": SCHEMA_VERSION,
        "record": "https://doi.org/10.5281/zenodo.13273331",
        "paper": "https://doi.org/10.1038/s41586-024-08449-y",
        "archives": {raw.name: {"bytes": raw.stat().st_size, "md5": got}, **rep_archive},
        "commit": _commit(),
        "credits": CREDITS,
    }
    files = {
        "threshold": threshold,
        "shots": shots_file,
        "decoding": decoding,
        "repetition": rep,
        "checks": {"schema_version": SCHEMA_VERSION, "checks": checks.rows},
    }
    return checks, {"manifest": manifest, **files}


def write(data_dir: Path) -> Path | None:
    checks, files = build(data_dir)
    for r in checks.rows:
        print(f"{r['status']:4s} {r['name']}: {r['detail']}")
    if not checks.ok:
        return None
    out = data_dir / "export"
    out.mkdir(exist_ok=True)
    blobs = {name: json.dumps(body, separators=(",", ":")) for name, body in files.items()}
    files["manifest"]["files"] = {
        f"{n}.json": hashlib.sha256(b.encode()).hexdigest()
        for n, b in blobs.items()
        if n != "manifest"
    }
    blobs["manifest"] = json.dumps(files["manifest"], indent=1)
    for name, blob in blobs.items():
        (out / f"{name}.json").write_text(blob, encoding="utf-8")
    return out
