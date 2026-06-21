#!/usr/bin/env python3
import argparse
import logging
import os
import shutil
import sys

from mdflow import utils
from mdflow.filenames import (
    LOG,
    SYSTEM_DATA,
    TRAJECTORY_STATS,
    CheckpointType,
    PDBType,
    TrajectoryType,
)


def get_name(system_dir):
    return utils.get_system_data(system_dir)["name"]


def build_routing_table():
    """Map known source filenames to their (subdir, output_name) within a traj dir."""
    routing = {}

    # PDBs are numbered by process order. This relies on the definition order of
    # PDBType in mdflow.filenames (original=0, ..., after_npt=7, dry_prod=8).
    for idx, pdb_type in enumerate(PDBType):
        routing[pdb_type.filename()] = ("pdbs", f"{idx}_{pdb_type.value}.pdb")

    for traj_type in TrajectoryType:
        routing[traj_type.filename()] = ("dcd", traj_type.filename())

    for checkpoint_type in CheckpointType:
        routing[checkpoint_type.filename()] = (
            "checkpoints",
            checkpoint_type.filename(),
        )

    routing[TRAJECTORY_STATS] = ("stats", TRAJECTORY_STATS)
    routing[LOG] = ("logs", LOG)
    routing[SYSTEM_DATA] = ("system_data", SYSTEM_DATA)

    return routing


def copy_file(src_path, system_root, subdir, out_name):
    dest_dir = os.path.join(system_root, subdir)
    os.makedirs(dest_dir, exist_ok=True)
    dest_path = os.path.join(dest_dir, out_name)
    shutil.copy2(src_path, dest_path)
    logging.info("Copied %s -> %s", src_path, dest_path)


def main():
    parser = argparse.ArgumentParser(
        description="Organize a system's output files into a per-category "
        "directory layout under output_dir/<name>/.",
    )

    parser.add_argument(
        "--system_dir",
        help="Directory containing all necessary system files",
        required=True,
    )
    parser.add_argument(
        "--output_dir",
        help="Output directory",
        required=True,
    )
    parser.add_argument(
        "--traj_number",
        required=True,
    )
    args = parser.parse_args()

    if not os.path.exists(args.system_dir):
        raise FileNotFoundError(f"Input directory not found: {args.system_dir}")

    name = get_name(args.system_dir)
    traj_root = os.path.join(args.output_dir, name, f"traj_{args.traj_number}")
    routing = build_routing_table()

    for entry in os.listdir(args.system_dir):
        src_path = os.path.join(args.system_dir, entry)
        if not os.path.isfile(src_path):
            continue

        if entry in routing:
            subdir, out_name = routing[entry]
        else:
            subdir, out_name = "other", entry

        copy_file(src_path, traj_root, subdir, out_name)


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)

    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
