#!/usr/bin/env python3
"""Dummy analysis module for production trajectories."""

import argparse
import logging
import os
import pickle
import shutil
import traceback

from mdflow import utils

logger = logging.getLogger(__name__)


def _safe_filesize(path):
    try:
        return os.path.getsize(path)
    except OSError:
        return 0


def calculate_rmsd(dcd_path):
    """Placeholder RMSD calculation using file size as a proxy."""
    size = _safe_filesize(dcd_path)
    return round((size % 1000) / 10.0, 3)


def calculate_radius_of_gyration(dcd_path):
    """Placeholder radius of gyration derived from file size."""
    size = _safe_filesize(dcd_path)
    return round((size % 500) / 5.0, 3)


def calculate_contact_score(dcd_path):
    """Placeholder contact score derived from file size."""
    size = _safe_filesize(dcd_path)
    return int(size % 100)


def analyze_complex(name, input_dir, output_dir):
    os.makedirs(output_dir, exist_ok=True)

    input_log = os.path.join(input_dir, f"{name}.log")
    output_log = os.path.join(output_dir, f"{name}.log")
    if os.path.exists(input_log):
        try:
            shutil.copy2(input_log, output_log)
        except OSError as exc:
            logger.warning("Failed to copy log for %s: %s", name, exc)

    file_handler = utils.add_complex_specific_logger(logger, name, output_log)

    try:
        dcd_path = os.path.join(input_dir, f"{name}.dcd")
        pkl_path = os.path.join(input_dir, f"{name}.pkl")

        if not os.path.exists(dcd_path):
            logger.warning("Skipping %s: missing DCD file %s", name, dcd_path)
            return
        if not os.path.exists(pkl_path):
            logger.warning("Skipping %s: missing PKL file %s", name, pkl_path)
            return

        with open(pkl_path, "rb") as handle:
            complex_dict = pickle.load(handle)

        logger.info("Running dummy analysis for %s", name)
        analysis_results = {
            "rmsd": calculate_rmsd(dcd_path),
            "radius_of_gyration": calculate_radius_of_gyration(dcd_path),
            "contact_score": calculate_contact_score(dcd_path),
        }

        complex_dict.setdefault("analysis", {}).update(analysis_results)

        output_pkl = os.path.join(output_dir, f"{name}.pkl")
        with open(output_pkl, "wb") as handle:
            pickle.dump(complex_dict, handle)

        utils.copy_complex_files(
            name,
            input_dir,
            output_dir,
            pdb=True,
            chk=True,
            dcd=True,
            pkl=False,
        )

        csv_path = os.path.join(input_dir, f"{name}.csv")
        if os.path.exists(csv_path):
            dest_csv = os.path.join(output_dir, f"{name}.csv")
            if not os.path.exists(dest_csv):
                os.symlink(csv_path, dest_csv)

        logger.info("Analysis complete for %s", name)
    except Exception as exc:
        logger.error("Failed analysis for %s: %s", name, exc)
        logger.error(traceback.format_exc())
    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


def main():
    parser = argparse.ArgumentParser(
        description="Run dummy trajectory analysis and update per-complex metadata.",
    )
    parser.add_argument("--input_dir", required=True, help="Directory with production outputs")
    parser.add_argument("--output_dir", required=True, help="Directory to store analysis results")
    args = parser.parse_args()

    if not os.path.exists(args.input_dir):
        raise FileNotFoundError(f"Input directory not found: {args.input_dir}")

    os.makedirs(args.output_dir, exist_ok=True)

    subdirs = [
        os.path.join(args.input_dir, entry)
        for entry in os.listdir(args.input_dir)
        if os.path.isdir(os.path.join(args.input_dir, entry))
    ]

    if not subdirs:
        logger.warning("No complexes found in %s", args.input_dir)

    for subdir in subdirs:
        name = os.path.basename(subdir)
        analyze_complex(name, subdir, os.path.join(args.output_dir, name))

    logger.info("All analyses finished")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
