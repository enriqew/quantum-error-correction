"""A few real shots of the distance-7 code, laid out for drawing.

Each detector is placed at the measure qubit it reads and at the cycle it closes: a bulk detector
compares a measure qubit's result with the cycle before, a final one compares the data qubits'
last measurement with the last cycle. The matching drawn is plain PyMatching's, from
`decode_to_edges_array`; the correlated decoders' choices are not exposed as edges, only their
verdicts.

Shots are chosen by rule, not by eye: the first shot of the experiment where every decoder is
right, the first where plain PyMatching is wrong and correlated PyMatching and Libra are right,
and the first where Libra is wrong.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pymatching

from qec.experiment import Experiment, unpack_b8

PATHWAYS = {
    "libra": "libra_decoder_with_rl_optimized_prior",
    "google_correlated": "correlated_matching_decoder_with_rl_optimized_prior",
}
PYMATCHING = {
    "pymatching_correlated": "pymatching_correlated_with_rl_optimized_prior",
    "pymatching": "pymatching_with_rl_optimized_prior",
}
PRIOR = "correlated_matching_decoder_with_rl_optimized_prior"


def detector_layout(exp: Experiment) -> list[tuple[float, float, int]]:
    meas = {tuple(q) for q in exp.metadata["meas_qubit_coords"]}
    out = []
    for _, c in sorted(exp.circuit.get_detector_coordinates().items()):
        triples = [tuple(c[i : i + 3]) for i in range(0, len(c), 3)]
        on_measure = [t for t in triples if (t[0], t[1]) in meas]
        x, y, _ = max(on_measure, key=lambda t: t[2])
        out.append((x, y, int(max(t[2] for t in triples))))
    return out


def verdicts(exp: Experiment, decoded_root: Path) -> dict[str, np.ndarray]:
    actual = exp.obs_flips_actual()
    out = {k: exp.obs_flips_predicted(p) == actual for k, p in PATHWAYS.items()}
    for k, p in PYMATCHING.items():
        data = (decoded_root / exp.path / p / "obs_flips_predicted.b8").read_bytes()
        out[k] = unpack_b8(data, exp.shots, 1)[:, 0] == actual
    return out


def pick(right: dict[str, np.ndarray]) -> dict[str, int]:
    rules = {
        "all_right": np.logical_and.reduce(list(right.values())),
        "plain_wrong": ~right["pymatching"] & right["pymatching_correlated"] & right["libra"],
        "libra_wrong": ~right["libra"],
    }
    return {name: int(np.flatnonzero(mask)[0]) for name, mask in rules.items()}


def build(exp: Experiment, decoded_root: Path) -> dict:
    layout = detector_layout(exp)
    right = verdicts(exp, decoded_root)
    events = np.unpackbits(
        exp.detection_events(), axis=1, count=exp.circuit.num_detectors, bitorder="little"
    ).astype(bool)
    matcher = pymatching.Matching.from_detector_error_model(exp.error_model(PRIOR))
    actual = exp.obs_flips_actual()
    shots = []
    for name, i in pick(right).items():
        edges = matcher.decode_to_edges_array(events[i])
        shots.append(
            {
                "rule": name,
                "index": i,
                "fired": [int(j) for j in np.flatnonzero(events[i])],
                "edges": [[int(a), int(b)] for a, b in edges],
                "flipped": bool(actual[i]),
                "right": {k: bool(v[i]) for k, v in right.items()},
            }
        )
    return {
        "experiment": exp.path,
        "distance": exp.distance,
        "basis": exp.basis,
        "rounds": exp.rounds,
        "data_qubits": exp.metadata["data_qubit_coords"],
        "measure_qubits": exp.metadata["meas_qubit_coords"],
        "detectors": [list(t) for t in layout],
        "share_right": {k: float(v.mean()) for k, v in right.items()},
        "shots": shots,
    }
