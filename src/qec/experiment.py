"""Reading memory experiments laid out as in Google's archives.

An archive holds one directory per experiment, `<patch>/<basis>/r<rounds>/` under a top directory,
each with `metadata.json`, `circuit_ideal.stim`, `detection_events.b8`, `obs_flips_actual.b8` and
`decoding_results/<pathway>/{error_model.dem, obs_flips_predicted.b8}`. A source is either that
tree on disk or the zip itself, read member by member so a 65 GB archive is never unpacked.

The b8 format packs each shot's bits little endian into whole bytes, the same layout PyMatching's
`decode_batch(bit_packed_shots=True)` takes, so shots stay packed from file to decoder.
"""

from __future__ import annotations

import json
import zipfile
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path, PurePosixPath

import numpy as np
import stim


class Source:
    """A tree of experiment files: a directory or a zip archive."""

    def __init__(self, path: str | Path):
        self.path = Path(path)
        self._zip = zipfile.ZipFile(self.path) if self.path.is_file() else None
        self._names: list[str] | None = None
        self._name_set: frozenset[str] = frozenset()

    def names(self) -> list[str]:
        if self._names is None:
            if self._zip is not None:
                self._names = [n for n in self._zip.namelist() if not n.endswith("/")]
            else:
                self._names = sorted(
                    p.relative_to(self.path).as_posix() for p in self.path.rglob("*") if p.is_file()
                )
            self._name_set = frozenset(self._names)
        return self._names

    def has(self, name: str) -> bool:
        self.names()
        return name in self._name_set

    def read(self, name: str) -> bytes:
        if self._zip is not None:
            return self._zip.read(name)
        return (self.path / name).read_bytes()

    def experiments(self) -> list[Experiment]:
        dirs = sorted(
            str(PurePosixPath(n).parent) for n in self.names() if n.endswith("/metadata.json")
        )
        return [Experiment(self, d) for d in dirs]


def unpack_b8(data: bytes, shots: int, bits: int) -> np.ndarray:
    """b8 bytes to a (shots, bits) bool array."""
    packed = packed_b8(data, shots, bits)
    return np.unpackbits(packed, axis=1, count=bits, bitorder="little").astype(bool)


def packed_b8(data: bytes, shots: int, bits: int) -> np.ndarray:
    """b8 bytes to a (shots, ceil(bits / 8)) uint8 array, checking the size first."""
    width = (bits + 7) // 8
    if len(data) != shots * width:
        raise ValueError(f"expected {shots} shots of {width} bytes, got {len(data)} bytes")
    return np.frombuffer(data, dtype=np.uint8).reshape(shots, width)


@dataclass(frozen=True)
class Experiment:
    source: Source
    path: str

    def read(self, name: str) -> bytes:
        """A file of this experiment, by its name inside the experiment's directory."""
        return self.source.read(f"{self.path}/{name}")

    _read = read

    @cached_property
    def metadata(self) -> dict:
        return json.loads(self._read("metadata.json"))

    @property
    def distance(self) -> int:
        return int(self.metadata["distance"])

    @property
    def basis(self) -> str:
        return str(self.metadata["basis"])

    @property
    def rounds(self) -> int:
        """Error correction cycles. The repetition code archive calls them `cycles`."""
        m = self.metadata
        return int(m["rounds"] if "rounds" in m else m["cycles"])

    @property
    def shots(self) -> int:
        return int(self.metadata["shots"])

    @property
    def patch(self) -> str:
        """`<patch>/<basis>/r<rounds>` in the surface code archive; `<basis>/sample_<nn>` in the
        repetition code one, where the sample stands in for the patch."""
        parts = PurePosixPath(self.path).parts
        return parts[-3] if parts[-1].startswith("r") else parts[-1]

    @cached_property
    def circuit(self) -> stim.Circuit:
        return stim.Circuit(self._read("circuit_ideal.stim").decode())

    def detection_events(self) -> np.ndarray:
        """Packed (shots, ceil(detectors / 8)) uint8."""
        return packed_b8(self._read("detection_events.b8"), self.shots, self.circuit.num_detectors)

    def obs_flips_actual(self) -> np.ndarray:
        """(shots,) bool: the observable flips a decoder must predict."""
        return self._observable(self._read("obs_flips_actual.b8"))

    def pathways(self) -> list[str]:
        prefix = f"{self.path}/decoding_results/"
        return sorted(
            {n[len(prefix) :].split("/")[0] for n in self.source.names() if n.startswith(prefix)}
        )

    def error_model(self, pathway: str) -> stim.DetectorErrorModel:
        return stim.DetectorErrorModel(
            self._read(f"decoding_results/{pathway}/error_model.dem").decode()
        )

    def has_predictions(self, pathway: str) -> bool:
        return self.source.has(f"{self.path}/decoding_results/{pathway}/obs_flips_predicted.b8")

    def obs_flips_predicted(self, pathway: str) -> np.ndarray:
        """(shots,) bool: Google's decoder's prediction for this pathway."""
        return self._observable(self._read(f"decoding_results/{pathway}/obs_flips_predicted.b8"))

    def _observable(self, data: bytes) -> np.ndarray:
        if self.circuit.num_observables != 1:
            raise ValueError(f"{self.path}: expected one observable")
        return unpack_b8(data, self.shots, 1)[:, 0]
