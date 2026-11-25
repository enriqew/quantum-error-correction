"""Decoding experiments with PyMatching, using a prior from the experiment's own pathways.

A PyMatching pathway is named `pymatching[_correlated]_with_<prior>`, where `<prior>` is the
pathway whose `error_model.dem` configured the matcher: for the real archive, Google's
`si1000` or `rl_optimized` models, taken from its correlated matching pathways.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pymatching

from qec.experiment import Experiment, unpack_b8


@dataclass(frozen=True)
class Decoded:
    pathway: str
    predictions: np.ndarray  # packed (shots, 1) uint8, b8 layout
    sha256: str

    def flips(self, shots: int) -> np.ndarray:
        return unpack_b8(self.predictions.tobytes(), shots, 1)[:, 0]


def pathway_name(prior: str, correlated: bool) -> str:
    """`pymatching[_correlated]_with_<prior name>`, the prior named as Google names it:
    `correlated_matching_decoder_with_si1000_prior` gives `pymatching_with_si1000_prior`."""
    return f"pymatching{'_correlated' if correlated else ''}_with_{prior.split('_with_')[-1]}"


def decode(exp: Experiment, prior: str, correlated: bool = False) -> Decoded:
    dem = exp.error_model(prior)
    matcher = pymatching.Matching.from_detector_error_model(dem, enable_correlations=correlated)
    predictions = matcher.decode_batch(
        exp.detection_events(),
        bit_packed_shots=True,
        bit_packed_predictions=True,
        enable_correlations=correlated,
    ).astype(np.uint8, copy=False)
    digest = hashlib.sha256(predictions.tobytes()).hexdigest()
    return Decoded(pathway_name(prior, correlated), predictions, digest)


def write(decoded: Decoded, exp: Experiment, out_root: Path) -> Path:
    """Store predictions under `out_root/<experiment>/<pathway>/` with their sha256 beside them."""
    out = out_root / exp.path / decoded.pathway
    out.mkdir(parents=True, exist_ok=True)
    (out / "obs_flips_predicted.b8").write_bytes(decoded.predictions.tobytes())
    (out / "obs_flips_predicted.sha256").write_text(decoded.sha256 + "\n")
    return out


def logical_errors(actual: np.ndarray, predicted: np.ndarray) -> int:
    if actual.shape != predicted.shape:
        raise ValueError(f"{actual.shape} actual flips against {predicted.shape} predictions")
    return int(np.count_nonzero(actual != predicted))
