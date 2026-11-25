"""The catalog: one row per experiment, and the logical errors of every decoder Google shipped.

Every later stage iterates over the catalog, never over a directory listing. Google's own
predictions are scored here rather than decoded, since they come with the archive.
"""

from __future__ import annotations

from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from qec.decode import logical_errors
from qec.experiment import Source

CATALOG_SCHEMA = pa.schema(
    [
        ("archive", pa.string()),
        ("path", pa.string()),
        ("patch", pa.string()),
        ("distance", pa.int16()),
        ("basis", pa.string()),
        ("rounds", pa.int16()),
        ("shots", pa.int32()),
        ("detectors", pa.int32()),
    ]
)

ERRORS_SCHEMA = pa.schema(
    [
        ("archive", pa.string()),
        ("path", pa.string()),
        ("pathway", pa.string()),
        ("errors", pa.int32()),
        ("shots", pa.int32()),
    ]
)


def build(archive: Path) -> tuple[pa.Table, pa.Table]:
    source = Source(archive)
    catalog, errors = [], []
    for exp in source.experiments():
        catalog.append(
            {
                "archive": archive.name,
                "path": exp.path,
                "patch": exp.patch,
                "distance": exp.distance,
                "basis": exp.basis,
                "rounds": exp.rounds,
                "shots": exp.shots,
                "detectors": exp.circuit.num_detectors,
            }
        )
        actual = exp.obs_flips_actual()
        for pathway in exp.pathways():
            if exp.has_predictions(pathway):
                k = logical_errors(actual, exp.obs_flips_predicted(pathway))
                errors.append(
                    {
                        "archive": archive.name,
                        "path": exp.path,
                        "pathway": pathway,
                        "errors": k,
                        "shots": exp.shots,
                    }
                )
    return (
        pa.Table.from_pylist(catalog, schema=CATALOG_SCHEMA),
        pa.Table.from_pylist(errors, schema=ERRORS_SCHEMA),
    )


def write(archive: Path, out_dir: Path) -> tuple[Path, Path]:
    catalog, errors = build(archive)
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = archive.stem
    cat_path, err_path = out_dir / f"{stem}.catalog.parquet", out_dir / f"{stem}.google.parquet"
    pq.write_table(catalog, cat_path)
    pq.write_table(errors, err_path)
    return cat_path, err_path
