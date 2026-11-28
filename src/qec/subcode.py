"""Smaller repetition codes cut out of the distance-29 chain.

The repetition code archive holds only distance 29. A run of d consecutive data qubits along the
chain, with the d - 1 measure qubits between them, is a distance-d repetition code on the same
shots: its detectors are the chain's detectors whose every coordinate lies on that run, and its
observable is the final measurement of one of its data qubits. As the paper does (following Chen
et al., Nature 595, 383 (2021)), smaller distances are subsampled from the large code this way.

The circuit in the archive is fully unrolled and annotates every detector with the (x, y, t) of each
measurement it compares, so the cut is a filter over its DETECTOR instructions. Detection events
and observable flips for the cut are then recomputed by Stim from the raw measurements and sweep
bits, which the archive ships, rather than sliced from the full code's files.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import stim

from qec.experiment import Experiment, packed_b8


@dataclass(frozen=True)
class Cut:
    distance: int
    start: int  # index of the first data qubit along the chain

    @property
    def name(self) -> str:
        return f"d{self.distance:02d}_from{self.start:02d}"


def chain(exp: Experiment) -> list[tuple[int, int]]:
    """The chain's qubits in order, data and measure alternating, starting and ending on data."""
    data = {tuple(q) for q in exp.metadata["data_qubits"]}
    order = [tuple(q) for q in exp.metadata["qubit_order"]]
    while order and order[-1] not in data:
        order.pop()
    if not order or order[0] not in data:
        raise ValueError(f"{exp.path}: qubit_order does not start on a data qubit")
    return order


def cuts(full_distance: int, distance: int) -> list[Cut]:
    return [Cut(distance, s) for s in range(full_distance - distance + 1)]


def cut_circuit(circuit: stim.Circuit, order: list[tuple[int, int]], cut: Cut) -> stim.Circuit:
    """The circuit with only the cut's detectors, and the observable on its last data qubit."""
    qubits = order[2 * cut.start : 2 * (cut.start + cut.distance) - 1]
    keep = set(qubits)
    obs_xy = qubits[-1]
    index_of = {
        tuple(int(v) for v in xy): q for q, xy in circuit.get_final_qubit_coordinates().items()
    }
    obs_qubit = index_of[obs_xy]

    out = stim.Circuit()
    last_m_targets: list[int] | None = None
    for inst in circuit.flattened():
        name = inst.name
        if name == "DETECTOR":
            args = inst.gate_args_copy()
            pairs = {(int(args[i]), int(args[i + 1])) for i in range(0, len(args), 3)}
            if pairs <= keep:
                out.append(inst)
        elif name == "OBSERVABLE_INCLUDE":
            continue
        else:
            out.append(inst)
            if name in ("M", "MZ", "MX", "MY", "MR", "MRZ", "MRX", "MRY"):
                last_m_targets = [t.value for t in inst.targets_copy()]
    if last_m_targets is None or obs_qubit not in last_m_targets:
        raise ValueError(f"{cut.name}: the observable's qubit is not in the final measurement")
    offset = len(last_m_targets) - last_m_targets.index(obs_qubit)
    out.append("OBSERVABLE_INCLUDE", [stim.target_rec(-offset)], 0)
    return out


def detection_events(exp: Experiment, sub: stim.Circuit) -> tuple[np.ndarray, np.ndarray]:
    """Packed detection events (shots, ceil(detectors / 8)) and observable flips (shots,) bool."""
    full = exp.circuit
    meas = packed_b8(exp.read("measurements.b8"), exp.shots, full.num_measurements)
    sweep = packed_b8(exp.read("sweep_bits.b8"), exp.shots, full.num_sweep_bits)
    dets, obs = sub.compile_m2d_converter().convert(
        measurements=meas, sweep_bits=sweep, separate_observables=True, bit_packed=True
    )
    flips = np.unpackbits(obs, axis=1, count=1, bitorder="little")[:, 0].astype(bool)
    return dets, flips


def cut_detector_indices(
    circuit: stim.Circuit, order: list[tuple[int, int]], cut: Cut
) -> np.ndarray:
    """Indices, in the full circuit, of the detectors a cut keeps (in the same order)."""
    keep = set(order[2 * cut.start : 2 * (cut.start + cut.distance) - 1])
    kept, index = [], 0
    for inst in circuit.flattened():
        if inst.name == "DETECTOR":
            args = inst.gate_args_copy()
            if {(int(args[i]), int(args[i + 1])) for i in range(0, len(args), 3)} <= keep:
                kept.append(index)
            index += 1
    return np.array(kept, dtype=np.int64)


def data_qubit_flips(exp: Experiment) -> np.ndarray:
    """(shots, data qubits along the chain) bool: each data qubit's observable flip.

    One Stim pass over the raw measurements, with one observable per data qubit and no detectors,
    gives every cut's observable at once (a cut's observable is its last data qubit).
    """
    circuit = exp.circuit
    order = chain(exp)
    data = order[0::2]
    index_of = {
        tuple(int(v) for v in xy): q for q, xy in circuit.get_final_qubit_coordinates().items()
    }
    out = stim.Circuit()
    last_m: list[int] | None = None
    for inst in circuit.flattened():
        if inst.name in ("DETECTOR", "OBSERVABLE_INCLUDE"):
            continue
        out.append(inst)
        if inst.name == "M":
            last_m = [t.value for t in inst.targets_copy()]
    assert last_m is not None
    for k, xy in enumerate(data):
        offset = len(last_m) - last_m.index(index_of[xy])
        out.append("OBSERVABLE_INCLUDE", [stim.target_rec(-offset)], k)
    meas = packed_b8(exp.read("measurements.b8"), exp.shots, circuit.num_measurements)
    sweep = packed_b8(exp.read("sweep_bits.b8"), exp.shots, circuit.num_sweep_bits)
    _, obs = out.compile_m2d_converter().convert(
        measurements=meas, sweep_bits=sweep, separate_observables=True, bit_packed=True
    )
    return np.unpackbits(obs, axis=1, count=len(data), bitorder="little").astype(bool)


def select_detectors(packed: np.ndarray, columns: np.ndarray, num_bits: int, chunk: int = 10_000):
    """Packed detection events restricted to some detector columns, a block of shots at a time
    (a full 100,000-shot sample unpacked would be 2.8 GB)."""
    width = (len(columns) + 7) // 8
    out = np.empty((packed.shape[0], width), dtype=np.uint8)
    for s in range(0, packed.shape[0], chunk):
        bits = np.unpackbits(packed[s : s + chunk], axis=1, count=num_bits, bitorder="little")
        out[s : s + chunk] = np.packbits(bits[:, columns], axis=1, bitorder="little")
    return out
