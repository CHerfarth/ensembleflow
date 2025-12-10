#!/usr/bin/env python3
import argparse
import logging
import os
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
            dcd_path, steps_per_write, atomSubset=protein_atoms_indices,
        ),
    )
    simulation.currentStep = 0
    simulation.step(total_steps)

    logger.info(f"Completed MD for: {name}")
    os.symlink(
        os.path.join(input_dir, name + ".pkl"),
        os.path.join(output_dir, name + ".pkl"),
    )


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
        if not os.path.exists(os.path.join(input_subdir, name + ".pdb")):
            continue
        if not os.path.exists(os.path.join(input_subdir, name + ".dcd")):
            continue
        if not os.path.exists(os.path.join(input_subdir, name + ".pkl")):
            continue
        if not os.path.exists(os.path.join(input_subdir, name + ".chk")):
            continue
        production(name, input_subdir, args.output_dir)

    logger.info("Production complete.")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
