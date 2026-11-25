"""From logical errors per experiment to ε per distance and Λ per decoder.

As in the paper (Fig. 1c and 1d captions, section VI.1): ε is fitted for each patch and basis
separately over its round counts, averaged over X and Z, then over the patches of a distance (9 at
d3, 4 at d5, 1 at d7); Λ is the regression of ln ε_d on (d + 1) / 2.

Every decoder is fitted over the same round counts: 10 and 30 to 250. The 13-round runs trained
Google's RL prior and Libra has no predictions for them, and a single round is dominated by state
preparation and measurement.
"""

from __future__ import annotations

from collections import defaultdict

import numpy as np
import pyarrow as pa

from qec.fit import Estimate, fit_eps, fit_lambda

EXCLUDED_ROUNDS = frozenset({1, 13})


def _mean(estimates: list[Estimate]) -> Estimate:
    values = np.array([e.value for e in estimates])
    errs = np.array([e.stderr for e in estimates])
    return Estimate(float(values.mean()), float(np.sqrt((errs**2).sum()) / len(errs)))


def per_distance(catalog: pa.Table, errors: pa.Table) -> dict[str, dict[int, Estimate]]:
    """{pathway: {distance: ε}} for every pathway that covers all its experiments' rounds."""
    meta = {r["path"]: r for r in catalog.to_pylist()}
    points: dict[tuple, list] = defaultdict(list)
    for r in errors.to_pylist():
        m = meta[r["path"]]
        if m["rounds"] in EXCLUDED_ROUNDS:
            continue
        points[(r["pathway"], m["distance"], m["patch"], m["basis"])].append(
            (m["rounds"], r["errors"], r["shots"])
        )
    expected_rounds = {m["rounds"] for m in meta.values()} - EXCLUDED_ROUNDS
    fits: dict[tuple, Estimate] = {}
    for key, rows in points.items():
        if {t for t, _, _ in rows} != expected_rounds:
            raise ValueError(f"{key}: rounds {sorted(t for t, _, _ in rows)} incomplete")
        fits[key] = fit_eps(*zip(*sorted(rows)))

    by_patch: dict[tuple, list[Estimate]] = defaultdict(list)
    for (pathway, d, patch, _basis), est in fits.items():
        by_patch[(pathway, d, patch)].append(est)
    by_distance: dict[tuple, list[Estimate]] = defaultdict(list)
    for (pathway, d, _patch), ests in by_patch.items():
        if len(ests) != 2:
            raise ValueError(f"{pathway} d{d} {_patch}: expected X and Z, got {len(ests)}")
        by_distance[(pathway, d)].append(_mean(ests))

    out: dict[str, dict[int, Estimate]] = defaultdict(dict)
    for (pathway, d), ests in by_distance.items():
        out[pathway][d] = _mean(ests)
    return dict(out)


def lambdas(eps: dict[str, dict[int, Estimate]]) -> dict[str, Estimate]:
    out = {}
    for pathway, by_d in eps.items():
        d = sorted(by_d)
        out[pathway] = fit_lambda(d, [by_d[x].value for x in d], [by_d[x].stderr for x in d])
    return out
