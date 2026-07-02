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


def build_rename_table(name, traj_index):
    """Map source filename -> output filename, all flat in the traj dir."""
    suffix = f"{traj_index}_{name}"
    table = {}

    for pdb_type in PDBType:
        table[pdb_type.filename()] = f"{pdb_type.value}_{suffix}.pdb"

    for traj_type in TrajectoryType:
        table[traj_type.filename()] = f"{traj_type.value}_{suffix}.dcd"

    for checkpoint_type in CheckpointType:
        table[checkpoint_type.filename()] = f"{checkpoint_type.value}_{suffix}.chk"

    table[TRAJECTORY_STATS] = f"stats_{suffix}.csv"
    table[LOG] = f"log_{suffix}.log"
    table[SYSTEM_DATA] = f"system_data_{suffix}.pkl"

    return table


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--system_dir", required=True)
    parser.add_argument("--output_dir", required=True)
    args = parser.parse_args()

    if not os.path.exists(args.system_dir):
        raise FileNotFoundError(f"Input directory not found: {args.system_dir}")

    system_data = utils.get_system_data(args.system_dir)
    name = system_data["name"]
    traj_index = system_data["traj_index"]
    suffix = f"{traj_index}_{name}"

    traj_out_dir = os.path.join(args.output_dir, name, f"{name}_{traj_index}")
    os.makedirs(traj_out_dir, exist_ok=True)

    rename_table = build_rename_table(name, traj_index)

    for entry in os.listdir(args.system_dir):
        src_path = os.path.join(args.system_dir, entry)
        if not os.path.isfile(src_path):
            continue

        out_name = rename_table.get(entry)
        if out_name is None:
            stem, ext = os.path.splitext(entry)
            out_name = f"{stem}_{suffix}{ext}"

        dest_path = os.path.join(traj_out_dir, out_name)
        shutil.move(src_path, dest_path)
        logging.info("Moved %s -> %s", src_path, dest_path)


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
