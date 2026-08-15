#!/usr/bin/env python3
import argparse
import logging
import os
import shutil
import sys
import traceback

from mdflow import utils
from mdflow.filenames import PDBType

logger = logging.getLogger(__name__)


def skip_relax(system_dir, output_dir, config):
<<<<<<< HEAD
    """Passthrough used when FastRelax is disabled: carries the capped PDB
=======
    """Passthrough used when FastRelax is disabled: carries the fixed PDB
>>>>>>> main
    forward unchanged as the RELAXED PDB, so downstream steps (PROPKA
    protonation) don't need to know whether FastRelax ran."""
    file_handler = utils.add_system_specific_logger(
        logger=logger, system_dir=output_dir,
    )

    try:
<<<<<<< HEAD
        logger.info("FastRelax disabled, carrying capped PDB forward unchanged...")
        capped_pdb_path = utils.get_pdb_filepath(system_dir, PDBType.CAPPED)
        relaxed_pdb_path = utils.get_pdb_filepath(output_dir, PDBType.RELAXED)
        shutil.copy2(capped_pdb_path, relaxed_pdb_path)
=======
        logger.info("FastRelax disabled, carrying fixed PDB forward unchanged...")
        fixed_pdb_path = utils.get_pdb_filepath(system_dir, PDBType.FIXED)
        relaxed_pdb_path = utils.get_pdb_filepath(output_dir, PDBType.RELAXED)
        shutil.copy2(fixed_pdb_path, relaxed_pdb_path)
>>>>>>> main

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed processing {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


def main():
    parser = argparse.ArgumentParser()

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
        "--mdconfig",
        help="Path to the MD configuration YAML file.",
        required=True,
    )
    args = parser.parse_args()

    config = utils.load_md_config(args.mdconfig)

    if not os.path.exists(args.system_dir):
        raise FileNotFoundError(f"Input directory not found: {args.system_dir}")

    os.makedirs(args.output_dir, exist_ok=True)
    system_data = dict(utils.get_system_data(args.system_dir))
    utils.dump_system_data(args.output_dir, system_data)
    utils.copy_pdb_files(args.system_dir, args.output_dir)
    utils.move_log_file(args.system_dir, args.output_dir)

    if not utils.system_data_present(args.system_dir) or not utils.pdb_present(
        args.system_dir,
<<<<<<< HEAD
        pdb_type=PDBType.CAPPED,
=======
        pdb_type=PDBType.FIXED,
>>>>>>> main
    ):
        logger.warning("Skipping, since missing required files!")
        return

    skip_relax(args.system_dir, args.output_dir, config)

    logger.info("FastRelax skip complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
