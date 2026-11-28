# Run on 2026-11-26 against X/sample_05; results in docs/REPETITION_LAMBDA.md.
# usage: uv run python scripts/compare_cut_priors.py X/sample_05
import sys

import numpy as np
import pymatching
import stim

from qec import subcode
from qec.config import ARCHIVE_REPETITION, raw_archive
from qec.experiment import Source, unpack_b8
from qec.fit import eps_from_point, fit_lambda


def cut_dem(dem, circuit, order, cut):
    pos = {xy: i for i, xy in enumerate(order)}
    lo, hi = (
        2 * cut.start,
        2 * (cut.start + cut.distance - 1),
    )  # chain positions of the cut's end data qubits
    where = []  # each detector at its measure qubit's position along the chain (odd positions)
    for _, c in sorted(circuit.get_detector_coordinates().items()):
        ps = [pos[(int(c[i]), int(c[i + 1]))] for i in range(0, len(c), 3)]
        m = [q for q in ps if q % 2 == 1]
        assert len(set(m)) == 1, ps
        where.append(m[0])
    inside = {}
    for k, w in enumerate(where):
        if lo < w < hi:
            inside[k] = len(inside)
    out = stim.DetectorErrorModel()
    dropped = 0
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        p = inst.args_copy()[0]
        comps, cur = [], []
        for t in inst.targets_copy():
            if t.is_separator():
                comps.append(cur)
                cur = []
            else:
                cur.append(t)
        comps.append(cur)
        new = []
        for comp in comps:
            dets = [t.val for t in comp if t.is_relative_detector_id()]
            obs = sum(1 for t in comp if t.is_logical_observable_id()) % 2
            right = sum(1 for d in dets if where[d] > hi) % 2
            keep = [inside[d] for d in dets if d in inside]
            flip = obs ^ right
            if not keep:
                dropped += flip
                continue
            new.append(
                [stim.target_relative_detector_id(d) for d in keep]
                + ([stim.target_logical_observable_id(0)] if flip else [])
            )
        if not new:
            continue
        targets = []
        for i, c in enumerate(new):
            if i:
                targets.append(stim.target_separator())
            targets += c
        out.append("error", p, targets)
    return out, dropped


def inside_of(circuit, order, cut):
    pos = {xy: i for i, xy in enumerate(order)}
    lo, hi = 2 * cut.start, 2 * (cut.start + cut.distance - 1)
    out = []
    for k, c in sorted(circuit.get_detector_coordinates().items()):
        m = [
            pos[(int(c[i]), int(c[i + 1]))]
            for i in range(0, len(c), 3)
            if pos[(int(c[i]), int(c[i + 1]))] % 2
        ]
        if lo < m[0] < hi:
            out.append(k)
    return out


src = Source(raw_archive(ARCHIVE_REPETITION))
e = next(x for x in src.experiments() if x.path.endswith(sys.argv[1]))
order = subcode.chain(e)
circ = e.circuit
rl = e.error_model("MWPM_decoder_with_RL_optimized_prior")
noisy = stim.Circuit(e.read("circuit_noisy_si1000.stim").decode())
dets = e.detection_events()
flips = subcode.data_qubit_flips(e)
# sanity: the whole chain cut leaves Google's DEM unchanged in effect
res = {}
for d in (5, 7, 9, 11):
    for cut in [subcode.Cut(d, s) for s in sorted({0, (29 - d) // 2, 29 - d})]:
        cols = subcode.cut_detector_indices(circ, order, cut)
        sub = subcode.select_detectors(dets, cols, circ.num_detectors)
        actual = flips[:, cut.start + cut.distance - 1]
        dem_rl, dropped = cut_dem(rl, circ, order, cut)
        assert sorted(inside_of(circ, order, cut)) == list(cols)
        for name, dem in (
            ("rl", dem_rl),
            (
                "si",
                subcode.cut_circuit(noisy, order, cut).detector_error_model(decompose_errors=True),
            ),
        ):
            m = pymatching.Matching.from_detector_error_model(dem)
            pred = unpack_b8(
                m.decode_batch(sub, bit_packed_shots=True, bit_packed_predictions=True)
                .astype(np.uint8)
                .tobytes(),
                e.shots,
                1,
            )[:, 0]
            res.setdefault((name, d), []).append(int((pred != actual).sum()))
        print(
            d,
            cut.start,
            "rl",
            res[("rl", d)][-1],
            "si",
            res[("si", d)][-1],
            "dropped",
            dropped,
            flush=True,
        )
for name in ("rl", "si"):
    eps = {
        d: np.mean([eps_from_point(k / e.shots, 1000) for k in res[(name, d)]])
        for d in (5, 7, 9, 11)
    }
    print(
        name,
        {d: f"{v:.3e}" for d, v in eps.items()},
        fit_lambda([5, 7, 9, 11], list(eps.values()), [v * 0.02 for v in eps.values()]).value,
    )
