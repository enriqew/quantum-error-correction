"""Where the data lives: `QEC_DATA_DIR`, from the environment or from `.env` at the repo root."""

from __future__ import annotations

import os
from pathlib import Path

ARCHIVE_105Q = "google_105Q_surface_code_d3_d5_d7.zip"
ARCHIVE_REPETITION = "google_72Q_repetition_code_d29.zip"

_ENV = Path(__file__).resolve().parents[2] / ".env"


def _dotenv() -> dict[str, str]:
    if not _ENV.is_file():
        return {}
    pairs = (line.split("=", 1) for line in _ENV.read_text().splitlines() if "=" in line)
    return {k.strip(): v.strip().strip('"') for k, v in pairs if not k.strip().startswith("#")}


def data_dir() -> Path | None:
    value = os.environ.get("QEC_DATA_DIR") or _dotenv().get("QEC_DATA_DIR")
    return Path(value) if value else None


def raw_archive(name: str) -> Path | None:
    """An archive under `<QEC_DATA_DIR>/raw/`, or None when it is not there."""
    root = data_dir()
    path = root / "raw" / name if root else None
    return path if path and path.is_file() else None
