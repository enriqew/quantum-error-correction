# Run on 2026-11-26 against X/sample_05; results in docs/REPETITION_LAMBDA.md.
# usage: uv run python scripts/compare_cut_choice.py X/sample_05 out.json
import json
import sys

import numpy as np
import pymatching
import stim

from qec import subcode
from qec.config import ARCHIVE_REPETITION, raw_archive
from qec.experiment import Source, unpack_b8
from qec.fit import eps_from_point, fit_lambda

src = Source(raw_archive(ARCHIVE_REPETITION))
e = next(x for x in src.experiments() if x.path.endswith(sys.argv[1]))
order = subcode.chain(e)
circ = e.circuit
noisy = stim.Circuit(e.read("circuit_noisy_si1000.stim").decode())
dets = e.detection_events()
flips = subcode.data_qubit_flips(e)
out = {}
for d in (5, 7, 9, 11):
    for s in range(29 - d + 1):
        cut = subcode.Cut(d, s)
        sub = subcode.select_detectors(
            dets, subcode.cut_detector_indices(circ, order, cut), circ.num_detectors
        )
        m = pymatching.Matching.from_detector_error_model(
            subcode.cut_circuit(noisy, order, cut).detector_error_model(decompose_errors=True)
        )
        pred = unpack_b8(
            m.decode_batch(sub, bit_packed_shots=True, bit_packed_predictions=True)
            .astype(np.uint8)
            .tobytes(),
            e.shots,
            1,
        )[:, 0]
        out[f"{d},{s}"] = int((pred != flips[:, s + d - 1]).sum())
    print(d, flush=True)
with open(sys.argv[2], "w") as fh:
    json.dump(out, fh)


def lam(pick):
    eps = {
        d: np.mean([eps_from_point(out[f"{d},{s}"] / e.shots, 1000) for s in pick(d)])
        for d in (5, 7, 9, 11)
    }
    return fit_lambda(
        [5, 7, 9, 11], list(eps.values()), [v * 0.02 for v in eps.values()]
    ).value, eps


print("all cuts", lam(lambda d: range(29 - d + 1)))
print("3 cuts  ", lam(lambda d: sorted({0, (29 - d) // 2, 29 - d})))
