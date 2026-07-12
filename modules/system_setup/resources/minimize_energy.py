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

def solvate(system_dir, output_dir, config):
    """
    """
    shared_cfg = config["shared"]
    setup_cfg = config["system_setup"]

    file_handler = utils.add_system_specific_logger(logger=logger, system_dir=output_dir)

    try:
        pdb_with_hydrogens = utils.get_from_pdbfile(system_dir, PDBType.WITH_SOLVENT)
        modeller = Modeller(pdb_with_hydrogens.topology, pdb_with_hydrogens.positions)

        simulation, system, integrator = utils.simulation_startup(
            modeller.topology,
            modeller.positions,
            temperature=shared_cfg["temperature"],
            friction=shared_cfg["friction"],
            timestep=shared_cfg["timestep"],
            nonbonded_cutoff=shared_cfg["nonbonded_cutoff"],
            forcefield_files=shared_cfg["forcefield_files"],
        )

        platform = simulation.context.getPlatform()
        logger.info(f"OpenMM platform: {platform.getName()}")
        logger.info("Minimizing energy...")

        energy_initial = simulation.context.getState(getEnergy=True).getPotentialEnergy()
        logger.info(f"Initial energy: {energy_initial}")

        #simulation.minimizeEnergy(maxIterations=setup_cfg["minimization_steps"])

        energy_final = simulation.context.getState(getEnergy=True).getPotentialEnergy()
        logger.info(f"Minimized energy: {energy_final}")

        positions = simulation.context.getState(getPositions=True).getPositions()

        utils.write_to_pdb_file(
            system_dir=output_dir,
            pdb_type=PDBType.ENERGY_MINIMIZED,
            topology=simulation.topology,
            positions=positions,
        )
        utils.log_coordinate_stats(positions, "post-minimization", logger)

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

    if (
        not utils.system_data_present(args.system_dir)
        or not utils.pdb_present(
            args.system_dir,
            pdb_type=PDBType.WITH_SOLVENT,
        )
    ):
        logger.warning("Skipping, since missing required files!")
        return

    solvate(args.system_dir, args.output_dir, config)

    logger.info("FastRelax complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
