#!/usr/bin/env python3
import argparse
import logging
import os
import sys
import traceback

import numpy as np
import openmm
from mdflow import utils
from mdflow.filenames import CheckpointType, PDBType, TrajectoryType
from openmm.app import PDBFile, StateDataReporter
import argparse
import csv
import logging
import os
import sys
import tempfile
import traceback

import subprocess

import openmm
import pdbfixer
import propka.run
import pyrosetta as pr
from mdflow import utils
from mdflow.filenames import CheckpointType, PDBType
from openmm.app import Modeller, PDBFile
from pyrosetta.rosetta.core.kinematics import MoveMap
from pyrosetta.rosetta.protocols.relax import FastRelax
from pyrosetta.rosetta.protocols.simple_moves import AlignChainMover

logger = logging.getLogger(__name__)

def fix(system_dir, output_dir, config):
    """
    """
    shared_cfg = config["shared"]

    file_handler = utils.add_system_specific_logger(logger=logger, system_dir=output_dir)

    try:
        logger.info("Finding and fixing missing residues...")
        pdb_path = utils.get_pdb_filepath(system_dir, PDBType.ORIGINAL)
        fixer = pdbfixer.PDBFixer(filename=pdb_path)
        fixer.findMissingResidues()
        if fixer.missingResidues:
            for (chain_idx, res_idx), residues in fixer.missingResidues.items():
                chain_id = list(fixer.topology.chains())[chain_idx].id
                logger.info(f"  PDBFixer missing residues: chain {chain_id} insert at pos {res_idx}: {residues}")
        else:
            logger.info("  PDBFixer: no missing residues")

        logger.info("Finding and fixing nonstandard residues/atoms...")
        fixer.findNonstandardResidues()
        if fixer.nonstandardResidues:
            for res, std_name in fixer.nonstandardResidues:
                logger.info(f"  PDBFixer nonstandard residue: {res.name} {res.id} chain {res.chain.id} → replaced with {std_name}")
        else:
            logger.info("  PDBFixer: no nonstandard residues")
        fixer.replaceNonstandardResidues()

        logger.info("Finding and fixing missing atoms...")
        fixer.findMissingAtoms()
        if fixer.missingAtoms:
            for res, atoms in fixer.missingAtoms.items():
                logger.info(f"  PDBFixer missing atoms: {res.name} {res.id} chain {res.chain.id}: {list(atoms)}")
        else:
            logger.info("  PDBFixer: no missing heavy atoms")
        if fixer.missingTerminals:
            for res, atoms in fixer.missingTerminals.items():
                logger.info(f"  PDBFixer missing terminal atoms: {res.name} {res.id} chain {res.chain.id}: {list(atoms)}")
        fixer.addMissingAtoms()
        utils.write_to_pdb_file(
            system_dir=output_dir,
            pdb_type=PDBType.FIXED,
            topology=fixer.topology,
            positions=fixer.positions,
        )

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

    if (
        not utils.system_data_present(args.system_dir)
        or not utils.pdb_present(
            args.system_dir,
            pdb_type=PDBType.ORIGINAL,
        )
    ):
        logger.warning("Skipping, since missing required files!")
        return

    os.makedirs(args.output_dir, exist_ok=True)
    system_data = dict(utils.get_system_data(args.system_dir))
    utils.dump_system_data(args.output_dir, system_data)
    utils.copy_pdb_files(args.system_dir, args.output_dir)
    utils.move_log_file(args.system_dir, args.output_dir)

    fix(args.system_dir, args.output_dir, config)

    logger.info("Equilibration complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
