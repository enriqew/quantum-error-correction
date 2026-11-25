"""python -m qec <stage> <archive file name>"""

from __future__ import annotations

import argparse
import sys

from qec import catalog, export, repetition, run
from qec.config import data_dir


def main() -> None:
    sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(prog="qec")
    parser.add_argument("stage", choices=["catalog", "decode", "repetition", "export"])
    parser.add_argument("archive", nargs="?", help="file name under <QEC_DATA_DIR>/raw/")
    parser.add_argument("--workers", type=int, default=None)
    args = parser.parse_args()

    root = data_dir()
    if root is None:
        raise SystemExit("QEC_DATA_DIR is not set")
    if args.stage == "export":
        out = export.write(root)
        raise SystemExit(0 if out else "export refused: a check failed")
    archive = root / "raw" / args.archive
    if args.stage == "catalog":
        for path in catalog.write(archive, root / "results"):
            print(path)
    elif args.stage == "repetition":
        print(repetition.run(archive, root, workers=args.workers))
    else:
        print(run.run(archive, root, workers=args.workers))


if __name__ == "__main__":
    main()
