"""Synthetic memory experiments in the archive's own layout.

Stim generates a rotated surface code memory circuit with uniform circuit-level depolarizing noise
at strength p, samples it, and the files are written exactly where Google's archive puts them, so
the code that reads, decodes and fits them is the code that runs on the real data. The detector
error model of the noisy circuit goes in as the pathway `true_prior`: the decoder knows the noise
exactly, which real data never allows.
"""

from __future__ import annotations

import json
from pathlib import Path

import stim

PRIOR = "true_prior"


def memory_circuit(distance: int, rounds: int, p: float, basis: str = "Z") -> stim.Circuit:
    return stim.Circuit.generated(
        f"surface_code:rotated_memory_{basis.lower()}",
        distance=distance,
        rounds=rounds,
        after_clifford_depolarization=p,
        before_round_data_depolarization=p,
        before_measure_flip_probability=p,
        after_reset_flip_probability=p,
    )


def write_experiment(
    root: Path, distance: int, rounds: int, p: float, shots: int, seed: int, basis: str = "Z"
) -> Path:
    exp = root / "synthetic" / f"d{distance}_p{p:g}" / basis / f"r{rounds:02d}"
    prior = exp / "decoding_results" / PRIOR
    prior.mkdir(parents=True, exist_ok=True)

    noisy = memory_circuit(distance, rounds, p, basis)
    ideal = memory_circuit(distance, rounds, 0.0, basis)
    sampler = noisy.compile_detector_sampler(seed=seed)
    dets, obs = sampler.sample(shots, separate_observables=True, bit_packed=True)

    (exp / "circuit_ideal.stim").write_text(str(ideal))
    (exp / "detection_events.b8").write_bytes(dets.tobytes())
    (exp / "obs_flips_actual.b8").write_bytes(obs.tobytes())
    dem = noisy.detector_error_model(decompose_errors=True)
    (prior / "error_model.dem").write_text(str(dem))
    meta = {"basis": basis, "rounds": rounds, "shots": shots, "distance": distance, "p": p}
    (exp / "metadata.json").write_text(json.dumps(meta))
    return exp


def write_sweep(root: Path, distances, rounds, p: float, shots: int, seed: int = 0) -> None:
    for i, d in enumerate(distances):
        for j, r in enumerate(rounds):
            write_experiment(root, d, r, p, shots, seed=seed + 1000 * i + j)
