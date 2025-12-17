#!/usr/bin/env python3
"""Aggregate per-complex pickle payloads into a single pandas DataFrame."""

import argparse
import logging
import pickle
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional

import pandas as pd

LOGGER = logging.getLogger(__name__)


def _discover_pickles(root: Path) -> Iterable[Path]:
    """Yield every .pkl file under the provided root directory."""
    if not root.exists():
        raise FileNotFoundError(f"Input directory not found: {root}")
    if not root.is_dir():
        raise NotADirectoryError(f"Input path is not a directory: {root}")
    for path in sorted(root.rglob("*.pkl")):
        if path.is_file():
            yield path


def _load_pickle(path: Path) -> Any:
    with path.open("rb") as handle:
        return pickle.load(handle)


def _flatten_dict(payload: Any, prefix: str = "", sep: str = ".") -> Dict[str, Any]:
    """Recursively flatten nested dicts while leaving other types untouched."""
    if not isinstance(payload, dict):
        key = prefix or "value"
        return {key: payload}

    flattened: Dict[str, Any] = {}
    for key, value in payload.items():
        child_key = f"{prefix}{sep}{key}" if prefix else str(key)
        if isinstance(value, dict):
            flattened.update(_flatten_dict(value, child_key, sep=sep))
        else:
            flattened[child_key] = value
    return flattened


def _collect_records(
    input_dir: Path,
    flatten_nested: bool = True,
    fail_on_error: bool = False,
) -> List[Dict[str, Any]]:
    records: List[Dict[str, Any]] = []
    for pkl_path in _discover_pickles(input_dir):
        try:
            payload = _load_pickle(pkl_path)
        except Exception as exc:  # pylint: disable=broad-except
            message = f"Failed to load {pkl_path}: {exc}"
            if fail_on_error:
                raise RuntimeError(message) from exc
            LOGGER.warning(message)
            continue

        if isinstance(payload, dict) and flatten_nested:
            row = _flatten_dict(payload)
        elif isinstance(payload, dict):
            row = dict(payload)
        else:
            row = {"value": payload}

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
    output_csv: Optional[Path],
    output_parquet: Optional[Path],
    flatten_nested: bool,
    fail_on_error: bool,
) -> pd.DataFrame:
    """Collect pickle payloads, persist optional outputs, and return the DataFrame."""
    records = _collect_records(
        input_dir=input_dir,
        flatten_nested=flatten_nested,
        fail_on_error=fail_on_error,
    )
    if not records:
        LOGGER.warning("No pickle files were discovered under %s", input_dir)
        return pd.DataFrame()

    df = pd.DataFrame(records)
    LOGGER.info("Collected %s pickle files into a %s x %s table", len(records), *df.shape)

    if output_csv is not None:
        output_csv.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(output_csv, index=False)
        LOGGER.info("Wrote CSV to %s", output_csv)

    if output_parquet is not None:
        output_parquet.parent.mkdir(parents=True, exist_ok=True)
        df.to_parquet(output_parquet, index=False)
        LOGGER.info("Wrote Parquet to %s", output_parquet)

    return df


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Collect every per-complex pickle emitted by the pipeline into a single "
            "pandas DataFrame and optionally persist CSV/Parquet outputs."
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
        help="Optional CSV path for the aggregated table (default: <input_dir>/aggregated_pickles.csv).",
    )
    parser.add_argument(
        "--output_parquet",
        type=Path,
        default=None,
        help="Optional Parquet path for the aggregated table (default: disabled).",
    )
    parser.add_argument(
        "--keep-nested",
        dest="flatten_nested",
        action="store_false",
        help="Store nested dictionaries as-is instead of flattening dotted column names.",
    )
    parser.add_argument(
        "--fail-on-error",
        action="store_true",
        help="Abort immediately if any pickle cannot be read.",
    )
    parser.set_defaults(flatten_nested=True)
    return parser.parse_args()


def main() -> None:
    logging.basicConfig(level=logging.INFO)
    args = _parse_args()
    output_csv = args.output_csv or (args.input_dir / "aggregated_pickles.csv")

    collect_pickles(
        input_dir=args.input_dir,
        output_csv=output_csv,
        output_parquet=args.output_parquet,
        flatten_nested=args.flatten_nested,
        fail_on_error=args.fail_on_error,
    )


if __name__ == "__main__":
    main()
