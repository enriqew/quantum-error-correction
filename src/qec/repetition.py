"""The repetition code: every sample's cuts decoded with PyMatching, then ε per distance and Λ.

A task is one sample (100,000 shots of 1,000 cycles): its detection events are read once, every
data qubit's observable flip comes from one Stim pass, and each cut is decoded from a column
selection of the detection events with an SI1000 prior built from the cut of the noisy circuit.
Three cuts per distance (start, middle and end of the chain; one at d29) were chosen on 2026-11-25
over all 195, at a fifth of the compute.

As in the paper (section IV and supplement VI.A): ε from the single 1,000-cycle point, averaged
over subsamples; Λ fitted per basis over d = 5 to 11; reported as (Λx + Λz)/2 ± |Λx − Λz|/2.
"""

from __future__ import annotations

import hashlib
import json
import os
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pymatching
import stim

from qec import subcode
from qec.experiment import Source, unpack_b8
from qec.fit import Estimate, eps_from_point, fit_lambda

FULL = 29
DISTANCES = tuple(range(3, FULL + 1, 2))
LAMBDA_DISTANCES = (5, 7, 9, 11)


def sample_cuts(distance: int, full: int = FULL) -> list[subcode.Cut]:
    starts = sorted({0, (full - distance) // 2, full - distance})
    return [subcode.Cut(distance, s) for s in starts]


def decode_cut(exp, order, noisy: stim.Circuit, dets: np.ndarray, cut: subcode.Cut) -> bytes:
    """One cut's predicted observable flips, packed b8: PyMatching on a column selection of the
    sample's detection events, with an SI1000 prior from the same cut of the noisy circuit."""
    cols = subcode.cut_detector_indices(exp.circuit, order, cut)
    sub = subcode.select_detectors(dets, cols, exp.circuit.num_detectors)
    dem = subcode.cut_circuit(noisy, order, cut).detector_error_model(decompose_errors=True)
    matcher = pymatching.Matching.from_detector_error_model(dem)
    pred = matcher.decode_batch(sub, bit_packed_shots=True, bit_packed_predictions=True)
    return pred.astype(np.uint8, copy=False).tobytes()


def noisy_circuit(exp) -> stim.Circuit:
    return stim.Circuit(exp.read("circuit_noisy_si1000.stim").decode())


def run_sample(archive: str, path: str, out_root: str) -> list[dict]:
    exp = next(e for e in Source(archive).experiments() if e.path == path)
    out = Path(out_root) / path
    out.mkdir(parents=True, exist_ok=True)
    order = subcode.chain(exp)
    noisy = noisy_circuit(exp)
    dets = exp.detection_events()
    flips = subcode.data_qubit_flips(exp)
    rows = []
    for d in DISTANCES:
        for cut in sample_cuts(d):
            start = time.perf_counter()
            pred = decode_cut(exp, order, noisy, dets, cut)
            actual = flips[:, cut.start + cut.distance - 1]
            errors = int(np.count_nonzero(unpack_b8(pred, exp.shots, 1)[:, 0] != actual))
            (out / f"{cut.name}.b8").write_bytes(pred)
            rows.append(
                {
                    "path": path,
                    "basis": exp.basis,
                    "distance": d,
                    "start": cut.start,
                    "errors": errors,
                    "shots": exp.shots,
                    "cycles": exp.rounds,
                    "seconds": round(time.perf_counter() - start, 3),
                    "sha256": hashlib.sha256(pred).hexdigest(),
                }
            )
    (out / "cuts.json").write_text(json.dumps(rows))
    return rows


def run(archive: Path, data_dir: Path, workers: int | None = None) -> Path:
    out_root = data_dir / "decoded" / archive.stem
    samples = [e.path for e in Source(archive).experiments()]
    todo = [p for p in samples if not (out_root / p / "cuts.json").is_file()]
    log = data_dir / "decoded" / f"{archive.stem}.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    workers = workers or max(1, (os.cpu_count() or 2) - 1)
    with log.open("a") as fh:
        fh.write(
            f"{time.strftime('%Y-%m-%dT%H:%M:%S')} start {len(todo)} samples, {workers} workers\n"
        )
        fh.flush()
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(run_sample, str(archive), p, str(out_root)): p for p in todo}
            for i, fut in enumerate(as_completed(futures), 1):
                p = futures[fut]
                try:
                    rows = fut.result()
                    secs = sum(r["seconds"] for r in rows)
                    fh.write(f"{time.strftime('%H:%M:%S')} {i}/{len(todo)} {p} {secs:.0f}s\n")
                except Exception as exc:  # noqa: BLE001 - logged, the sample stays undone
                    fh.write(f"{i}/{len(todo)} FAILED {p}: {exc!r}\n")
                fh.flush()
        fh.write(f"{time.strftime('%Y-%m-%dT%H:%M:%S')} done\n")
    return collect(out_root, data_dir / "results" / f"{archive.stem}.cuts.json")


def collect(out_root: Path, target: Path) -> Path:
    rows = [r for p in sorted(out_root.rglob("cuts.json")) for r in json.loads(p.read_text())]
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(rows))
    return target


def per_distance(rows: list[dict]) -> dict[str, dict[int, Estimate]]:
    """{basis: {distance: ε}}: each cut's errors summed over samples, ε from the single point,
    averaged over cuts. The uncertainty is binomial on each cut, propagated to the mean."""
    by_cut: dict[tuple, list[int]] = defaultdict(lambda: [0, 0, 0])
    for r in rows:
        acc = by_cut[(r["basis"], r["distance"], r["start"])]
        acc[0] += r["errors"]
        acc[1] += r["shots"]
        acc[2] = r["cycles"]
    by_d: dict[tuple, list[Estimate]] = defaultdict(list)
    for (basis, d, _start), (k, n, t) in by_cut.items():
        p = k / n
        eps = eps_from_point(p, t)
        # dε/dp = (1 - 2p)^(1/t - 1) / t
        dp = np.sqrt(max(p, 0.5 / n) * (1 - p) / n)
        by_d[(basis, d)].append(Estimate(eps, float((1 - 2 * p) ** (1 / t - 1) / t * dp)))
    out: dict[str, dict[int, Estimate]] = defaultdict(dict)
    for (basis, d), ests in by_d.items():
        values = np.array([e.value for e in ests])
        errs = np.array([e.stderr for e in ests])
        out[basis][d] = Estimate(float(values.mean()), float(np.sqrt((errs**2).sum()) / len(errs)))
    return dict(out)


def lambda_repetition(eps: dict[str, dict[int, Estimate]]) -> tuple[Estimate, dict[str, Estimate]]:
    per_basis = {}
    for basis, by_d in eps.items():
        d = list(LAMBDA_DISTANCES)
        per_basis[basis] = fit_lambda(d, [by_d[x].value for x in d], [by_d[x].stderr for x in d])
    x, z = per_basis["X"].value, per_basis["Z"].value
    return Estimate((x + z) / 2, abs(x - z) / 2), per_basis


def summary(rows: list[dict]) -> dict:
    """What the page draws: ε per basis and distance, each cut's ε, Λ, and the run in time order.

    A distance with no logical error has no ε, only an upper bound: the ε a single error in all of
    its shots would have given. Samples were acquired one after another, so per-sample errors are
    also the code's behaviour over the 5.5 hours of the run.
    """
    eps = per_distance(rows)
    lam, per_basis = lambda_repetition(eps)
    out: dict = {
        "distances": list(DISTANCES),
        "lambda_distances": list(LAMBDA_DISTANCES),
        "bases": {},
    }
    for basis in sorted(eps):
        mine = [r for r in rows if r["basis"] == basis]
        cycles = mine[0]["cycles"]
        by_d: dict = {}
        for d in DISTANCES:
            at = [r for r in mine if r["distance"] == d]
            k, n = sum(r["errors"] for r in at), sum(r["shots"] for r in at)
            cuts: dict[int, list[int]] = defaultdict(lambda: [0, 0])
            for r in at:
                cuts[r["start"]][0] += r["errors"]
                cuts[r["start"]][1] += r["shots"]
            by_d[str(d)] = {
                "eps": [eps[basis][d].value, eps[basis][d].stderr],
                "errors": k,
                "shots": n,
                "bound": eps_from_point(1 / n, cycles) if k == 0 else None,
                "cuts": [
                    [s, eps_from_point(ce / cn, cycles)] for s, (ce, cn) in sorted(cuts.items())
                ],
            }
        samples = sorted({r["path"] for r in mine})
        out["bases"][basis] = {
            "samples": len(samples),
            "cycles": cycles,
            "by_distance": by_d,
            "lambda": [per_basis[basis].value, per_basis[basis].stderr],
            # per sample, in acquisition order: errors at each distance, summed over its cuts
            "over_time": [
                [int(p.rsplit("_", 1)[1])]
                + [
                    sum(r["errors"] for r in mine if r["path"] == p and r["distance"] == d)
                    for d in DISTANCES
                ]
                for p in samples
            ],
        }
    out["lambda"] = [lam.value, lam.stderr]
    return out
