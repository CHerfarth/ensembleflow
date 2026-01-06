#!/usr/bin/env python3
"""Aggregate per-complex pickle payloads into a single pandas DataFrame."""

from __future__ import annotations

import argparse
import logging
import pickle
from pathlib import Path
from typing import TYPE_CHECKING, Any

import pandas as pd

if TYPE_CHECKING:
    from collections.abc import Iterable

LOGGER = logging.getLogger(__name__)


def _discover_pickles(root: Path) -> Iterable[Path]:
    """Yield every .pkl file in immediate subdirectories of root (non-recursive)."""
    if not root.exists():
        raise FileNotFoundError(f"Input directory not found: {root}")
    if not root.is_dir():
        raise NotADirectoryError(f"Input path is not a directory: {root}")

    pkl_files = []
    for subdir in root.iterdir():
        if subdir.is_dir():
            pkl_files.extend(subdir.glob("*.pkl"))

    for path in sorted(pkl_files):
        if path.is_file():
            yield path


def _load_pickle(path: Path) -> Any:
    with path.open("rb") as handle:
        return pickle.load(handle)


def _collect_records(
    input_dir: Path,
) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for pkl_path in _discover_pickles(input_dir):
        try:
            payload = _load_pickle(pkl_path)
        except Exception as exc:  # pylint: disable=broad-except
            message = f"Failed to load {pkl_path}: {exc}"
            LOGGER.warning(message)
            continue

        row = dict(payload)

        try:
            rel_path = pkl_path.relative_to(input_dir)
        except ValueError:
            rel_path = pkl_path

        row["__source_relpath"] = str(rel_path)
        row["__source_dir"] = str(rel_path.parent)
        row["__source_name"] = pkl_path.stem
        records.append(row)
    return records


def collect_pickles(
    input_dir: Path,
    output_csv: Path | None,
) -> pd.DataFrame:
    """Collect pickle payloads, persist optional outputs, and return the DataFrame."""
    records = _collect_records(
        input_dir=input_dir,
    )
    if not records:
        LOGGER.warning("No pickle files were discovered under %s", input_dir)
        return pd.DataFrame()

    df = pd.DataFrame(records)
    LOGGER.info(
        "Collected %s pickle files into a %s x %s table",
        len(records),
        *df.shape,
    )

    if output_csv is not None:
        output_csv.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(output_csv, index=False)
        LOGGER.info("Wrote CSV to %s", output_csv)

    return df


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Collect per-complex pickle payloads into a single pandas DataFrame"
            " and optionally persist CSV/Parquet outputs."
        ),
    )
    parser.add_argument(
        "--input_dir",
        required=True,
        type=Path,
        help="Directory containing per-complex subfolders with .pkl files.",
    )
    parser.add_argument(
        "--output_csv",
        type=Path,
        default=None,
        help=(
            "Optional CSV path for the aggregated table."
            " Default: <input_dir>/aggregated_pickles.csv"
        ),
    )
    return parser.parse_args()


def main() -> None:
    logging.basicConfig(level=logging.INFO)
    args = _parse_args()
    output_csv = args.output_csv or (args.input_dir / "aggregated_pickles.csv")

    collect_pickles(
        input_dir=args.input_dir,
        output_csv=output_csv,
    )


if __name__ == "__main__":
    main()
