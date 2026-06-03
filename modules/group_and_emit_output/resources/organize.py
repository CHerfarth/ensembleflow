#!/usr/bin/env python3
import argparse
import logging
import os
import shutil
import sys

from mdflow import utils
from mdflow.filenames import (
    CHECKPOINT,
    ENERGY_MINIMIZED_PDB,
    EQUILIBRATED_PDB,
    LOG,
    SYSTEM_DATA,
    TRAJECTORY,
    TRAJECTORY_STATS,
)


def get_name(system_dir):
    name = utils.get_system_data(system_dir)["name"]
    return name


def build_routing_table(traj_number):
    """Map known source filenames to their (subdir, output_name)."""
    return {
        ENERGY_MINIMIZED_PDB: ("pdbs", f"minimized_{traj_number}.pdb"),
        EQUILIBRATED_PDB: ("pdbs", f"equilibrated_{traj_number}.pdb"),
        TRAJECTORY: ("trajectories", f"traj_{traj_number}.dcd"),
        TRAJECTORY_STATS: ("stats", f"stats_{traj_number}.csv"),
        CHECKPOINT: ("checkpoints", f"checkpoint_{traj_number}.chk"),
        LOG: ("logs", f"log_{traj_number}.log"),
        SYSTEM_DATA: ("system_data", f"system_data_{traj_number}.pkl"),
    }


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
    system_root = os.path.join(args.output_dir, name)
    routing = build_routing_table(args.traj_number)

    for entry in os.listdir(args.system_dir):
        src_path = os.path.join(args.system_dir, entry)
        if not os.path.isfile(src_path):
            continue

        if entry in routing:
            subdir, out_name = routing[entry]
        else:
            stem, ext = os.path.splitext(entry)
            subdir, out_name = "other", f"{stem}_{args.traj_number}{ext}"

        copy_file(src_path, system_root, subdir, out_name)


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)

    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
