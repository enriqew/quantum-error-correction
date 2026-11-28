"""Decoding a whole archive with PyMatching across processes.

A task is one experiment, one prior and plain or correlated matching. Each finished task leaves
its predictions, their sha256 and a `result.json` under `<data>/decoded/`, so a rerun skips what is
done and a stopped run resumes. Tasks run largest first (detectors times shots), which keeps the
pool busy to the end instead of waiting on one big experiment started last.
"""

from __future__ import annotations

import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from qec.decode import decode, logical_errors, pathway_name, write
from qec.experiment import Source

# Google's correlated matching pathways carry the two priors the paper uses for the surface code.
SURFACE_PRIORS = (
    "correlated_matching_decoder_with_si1000_prior",
    "correlated_matching_decoder_with_rl_optimized_prior",
)


@dataclass(frozen=True)
class Task:
    archive: str
    path: str
    prior: str
    correlated: bool
    cost: int

    @property
    def pathway(self) -> str:
        return pathway_name(self.prior, self.correlated)


def result_file(out_root: Path, task: Task) -> Path:
    return out_root / task.path / task.pathway / "result.json"


def run_task(task: Task, out_root: str) -> dict:
    out = Path(out_root)
    exp = next(e for e in Source(task.archive).experiments() if e.path == task.path)
    start = time.perf_counter()
    decoded = decode(exp, task.prior, task.correlated)
    seconds = time.perf_counter() - start
    write(decoded, exp, out)
    row = {
        "path": task.path,
        "pathway": decoded.pathway,
        "errors": logical_errors(exp.obs_flips_actual(), decoded.flips(exp.shots)),
        "shots": exp.shots,
        "seconds": round(seconds, 3),
        "sha256": decoded.sha256,
        "pid": os.getpid(),
    }
    result_file(out, task).write_text(json.dumps(row))
    return row


def tasks_for(archive: Path, priors, variants=(False, True)) -> list[Task]:
    tasks = []
    for exp in Source(archive).experiments():
        cost = exp.circuit.num_detectors * exp.shots
        for prior in priors:
            for correlated in variants:
                tasks.append(Task(str(archive), exp.path, prior, correlated, cost))
    return sorted(tasks, key=lambda t: -t.cost)


def run(archive: Path, data_dir: Path, priors=SURFACE_PRIORS, workers: int | None = None) -> Path:
    out_root = data_dir / "decoded" / archive.stem
    todo = [t for t in tasks_for(archive, priors) if not result_file(out_root, t).is_file()]
    log = data_dir / "decoded" / f"{archive.stem}.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    workers = workers or max(1, (os.cpu_count() or 2) - 1)
    with log.open("a") as fh:
        fh.write(
            f"{time.strftime('%Y-%m-%dT%H:%M:%S')} start {len(todo)} tasks, {workers} workers\n"
        )
        fh.flush()
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(run_task, t, str(out_root)): t for t in todo}
            for i, fut in enumerate(as_completed(futures), 1):
                t = futures[fut]
                try:
                    r = fut.result()
                    fh.write(f"{i}/{len(todo)} {t.path} {r['pathway']} {r['seconds']}s\n")
                except Exception as exc:  # noqa: BLE001 - logged, the task stays undone
                    fh.write(f"{i}/{len(todo)} FAILED {t.path} {t.pathway}: {exc!r}\n")
                fh.flush()
        fh.write(f"{time.strftime('%Y-%m-%dT%H:%M:%S')} done\n")
    return collect(out_root, data_dir / "results" / f"{archive.stem}.pymatching.parquet")


def collect(out_root: Path, target: Path) -> Path:
    rows = [json.loads(p.read_text()) for p in sorted(out_root.rglob("result.json"))]
    target.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows), target)
    return target
