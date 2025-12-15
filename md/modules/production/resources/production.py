#!/usr/bin/env python3
import argparse
import logging
import os
import shutil
import traceback
from sys import stdout

import openmm
from mdflow import utils
from openmm.app import PDBFile

logger = logging.getLogger(__name__)


def get_protein_atoms_indices(topology):
    protein_atoms_indices = []
    for chain in topology.chains():
        for residue in chain.residues():
            if residue.isProtein():
                for atom in residue.atoms():
                    protein_atoms_indices.append(atom.index)
    return protein_atoms_indices


def production(name, input_dir, output_dir):
    os.makedirs(output_dir, exist_ok=True)

    input_log_path = os.path.join(input_dir, f"{name}.log")
    output_log_path = os.path.join(output_dir, f"{name}.log")
    if os.path.exists(input_log_path):
        try:
            shutil.copy2(input_log_path, output_log_path)
        except OSError as e:
            logger.info(f"Warning: Could not copy log file: {e}")

    file_handler = utils.add_complex_specific_logger(logger, name, output_log_path)

    try:
        logger.info(f"========== Starting Production: {name} ==========")
        if os.path.exists(input_log_path):
            logger.info(f"Previous log file copied from: {input_log_path}")

        pdb_file = os.path.join(input_dir, name + ".pdb")
        pdb = PDBFile(pdb_file)
        simulation, system, integrator = utils.simulation_startup(
            pdb.topology,
            pdb.positions,
        )
        production_time_in_ps = 200
        write_frequency_in_ps = 1
        protein_atoms_indices = get_protein_atoms_indices(pdb.topology)
        logger.info(f"Protein atoms to be saved in DCD: {protein_atoms_indices}")

        total_steps = int(
            production_time_in_ps
            * openmm.unit.picosecond
            / simulation.integrator.getStepSize(),
        )
        steps_per_write = int(
            write_frequency_in_ps
            * openmm.unit.picosecond
            / simulation.integrator.getStepSize(),
        )

        logger.info(f"Starting production MD for: {name}")
        simulation.reporters.clear()  # Clear previous reporters
        simulation.context.reinitialize(preserveState=True)
        dcd_path = os.path.join(output_dir, name + ".dcd")
        log_path = os.path.join(output_dir, name + ".csv")
        simulation.reporters.append(
            openmm.app.StateDataReporter(
                stdout,
                steps_per_write,
                step=True,
                potentialEnergy=True,
                temperature=True,
                progress=True,
                remainingTime=True,
                speed=True,
                totalSteps=total_steps,
                separator="\t",
            ),
        )
        simulation.reporters.append(
            openmm.app.StateDataReporter(
                log_path,
                steps_per_write,
                step=True,
                potentialEnergy=True,
                kineticEnergy=True,
                totalEnergy=True,
                temperature=True,
                progress=True,
                remainingTime=True,
                speed=True,
                totalSteps=total_steps,
                separator=",",
            ),
        )
        simulation.reporters.append(
            openmm.app.DCDReporter(
                dcd_path,
                steps_per_write,
                atomSubset=protein_atoms_indices,
            ),
        )
        simulation.currentStep = 0
        simulation.step(total_steps)

        checkpoint_file = os.path.join(output_dir, name + ".chk")
        simulation.saveCheckpoint(checkpoint_file)

        logger.info(f"Completed MD for: {name}")
        utils.copy_complex_files(
            name,
            input_dir,
            output_dir,
            pkl=True,
        )
        logger.info(f"========== Production Complete: {name} ==========")
    except Exception as e:
        logger.error(f"Failed production for {name}: {e}")
        logger.error(traceback.format_exc())
    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


def main():
    parser = argparse.ArgumentParser(
        description="Process a CSV file to mutate and merge chains in PDB files.",
    )

    parser.add_argument(
        "--input_dir",
        help="Directory containing energy minimized PDB files to equilibrate",
        required=True,
    )
    parser.add_argument(
        "--output_dir",
        help="Directory to save equilibrated systems",
        required=True,
    )
    args = parser.parse_args()
    # Iterate over all directories in input_dir
    input_dirs = [
        os.path.join(args.input_dir, d)
        for d in os.listdir(args.input_dir)
        if os.path.isdir(os.path.join(args.input_dir, d))
    ]
    if not input_dirs:
        raise FileNotFoundError(f"No directories found in {args.input_dir}")

    for input_subdir in input_dirs:
        name = os.path.basename(input_subdir)
        required_files = [
            f"{name}.pdb",
            f"{name}.dcd",
            f"{name}.pkl",
            f"{name}.chk",
            f"{name}.log",
        ]
        missing_files = [
            f
            for f in required_files
            if not os.path.exists(os.path.join(input_subdir, f))
        ]
        if missing_files:
            logger.warning(
                f"Skipping {name}: Missing required files in {input_subdir}: {', '.join(missing_files)}",
            )
            utils.copy_complex_files(
                name,
                input_subdir,
                args.output_dir,
                pdb=True,
                chk=True,
                dcd=True,
                pkl=True,
                log=True,
            )
            continue
        production(name, input_subdir, args.output_dir)

    logger.info("Production complete.")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
