#!/usr/bin/env python3
import argparse
import csv
import logging
import os
import sys
import tempfile
import traceback

import openmm
import pdbfixer
import pyrosetta as pr
from mdflow import utils
from mdflow.filenames import CheckpointType, PDBType
from openmm.app import Modeller, PDBFile
from pyrosetta.rosetta.core.kinematics import MoveMap
from pyrosetta.rosetta.protocols.relax import FastRelax
from pyrosetta.rosetta.protocols.simple_moves import AlignChainMover

logger = logging.getLogger(__name__)

def process_pdb_row(row, output_dir, config):
    """
    Processes a single row from the CSV.
    """
    name = row["name"]
    pdb_path = row["pdb_path"]

    os.makedirs(output_dir, exist_ok=True)

    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        logger.info(f"========== Starting Processing: {name} ==========")
        logger.info(f"Input PDB: {pdb_path}")
        logger.info(f"Output Directory: {output_dir}")

        fixer = pdbfixer.PDBFixer(filename=pdb_path)
        utils.write_to_pdb_file(
            system_dir=output_dir,
            pdb_type=PDBType.ORIGINAL,
            topology=fixer.topology,
            positions=fixer.positions,
        )

        system_data = {}
        for key in row:
            system_data[key] = row[key]
        if "ligand_chains" in system_data:
            system_data["ligand_chains"] = utils.parse_chain_field(
                system_data["ligand_chains"],
                "ligand_chains",
            )
        if "receptor_chains" in system_data:
            system_data["receptor_chains"] = utils.parse_chain_field(
                system_data["receptor_chains"],
                "receptor_chains",
            )
        utils.dump_system_data(system_dir=output_dir, system_data=system_data)

    except Exception as e:
        logger.error(f"Failed processing {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)
        return output_dir


def main():
    parser = argparse.ArgumentParser(
        description="Process a CSV file to mutate and merge chains in PDB files.",
    )
    parser.add_argument("--csv_file", help="Path to the input CSV file.", required=True)
    parser.add_argument(
        "--output_dir",
        help="Directory to save preprocessed PDBs and their data",
        required=True,
    )
    parser.add_argument(
        "--mdconfig",
        help="Path to the MD configuration YAML file.",
        required=True,
    )
    parser.add_argument(
        "--name_output",
        help=(
            "Name of the env var for the last system in the csv. The name is "
            "written to '<name_env>' so the calling shell can export it."
        ),
        default="SYSTEM_NAME",
    )
    args = parser.parse_args()

    config = utils.load_md_config(args.mdconfig)

    if not os.path.exists(args.csv_file):
        logger.error("Input CSV file not found: %s", args.csv_file)

    os.makedirs(args.output_dir, exist_ok=True)

    with open(args.csv_file, encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row in reader:
            process_pdb_row(row, args.output_dir, config)
            system_data = utils.get_system_data(system_dir=args.output_dir)
            with open(f"{args.name_output}", "w") as name_file:
                name_file.write(system_data["name"])

    logger.info("All rows processed.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
