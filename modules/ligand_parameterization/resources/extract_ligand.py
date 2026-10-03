#!/usr/bin/env python3
"""
Pulls one small-molecule ligand residue's HETATM records out of the
original, untouched input PDB - ahead of the GAFF2/antechamber track.

Deliberately reads PDBType.ORIGINAL rather than any protein-track output:
fix_pdb.py strips this residue out before PDBFixer ever runs (see
strip_hetatm_residue in mdflow.utils), so the protein track is not a valid
source for it once that step has run.

Systems without a `ligand_resname` set just pass through with
system_data["has_ligand"] = False - this module is a no-op for protein-only
rows, matching how run_fastrelax etc. gate optional steps via config/CSV
rather than every row needing every column.
"""

import argparse
import logging
import os
import sys
import traceback

from mdflow import utils
from mdflow.filenames import LigandPDBType, PDBType

logger = logging.getLogger(__name__)


def extract_ligand(system_dir, output_dir, config):
    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        system_data = utils.get_system_data(system_dir)
        resname = system_data.get("ligand_resname")

        if not resname:
            logger.info("No ligand_resname set for this system; nothing to extract.")
            system_data["has_ligand"] = False
            utils.dump_system_data(output_dir, system_data)
            return

        original_pdb_path = utils.get_pdb_filepath(system_dir, PDBType.ORIGINAL)
        raw_ligand_path = utils.get_ligand_pdb_filepath(output_dir, LigandPDBType.RAW)

        n_instances = utils.extract_hetatm_residue(
            original_pdb_path,
            resname,
            raw_ligand_path,
            logger=logger,
        )
        if n_instances == 0:
            raise ValueError(
                f"No HETATM records found for ligand_resname={resname!r} in "
                f"{original_pdb_path}",
            )

        logger.info(
            f"Extracted ligand {resname!r} ({n_instances} residue instance(s) "
            f"found in the input) -> {raw_ligand_path}",
        )
        system_data["has_ligand"] = True
        utils.dump_system_data(output_dir, system_data)

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed extracting ligand for {name}: {e}")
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

    if not utils.system_data_present(args.system_dir):
        logger.warning("Skipping, since missing required files!")
        return

    extract_ligand(args.system_dir, args.output_dir, config)

    logger.info("Ligand extraction complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
