#!/usr/bin/env python3
import argparse
import glob
import logging
import os
from sys import stdout

import numpy as np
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

    total_steps = int(production_time_in_ps * openmm.unit.picosecond / simulation.integrator.getStepSize())
    steps_per_write = int(write_frequency_in_ps * openmm.unit.picosecond / simulation.integrator.getStepSize())

    logger.info(f"Starting production MD for: {name}")
    simulation.reporters.clear()  # Clear previous reporters
    simulation.context.reinitialize(preserveState=True)
    dcd_path = os.path.join(output_dir, name + '.dcd')
    log_path = os.path.join(output_dir, name + '.csv')
    simulation.reporters.append(openmm.app.StateDataReporter(stdout, steps_per_write, step=True, potentialEnergy=True, temperature=True, progress=True, remainingTime=True, speed=True, totalSteps=total_steps, separator='\t'))
    simulation.reporters.append(openmm.app.StateDataReporter(log_path, steps_per_write, step=True, potentialEnergy=True, kineticEnergy=True, totalEnergy=True, temperature=True, progress=True, remainingTime=True, speed=True, totalSteps=total_steps, separator=','))
    simulation.reporters.append(openmm.app.DCDReporter(dcd_path, steps_per_write, atomSubset=protein_atoms_indices))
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
    pdb_files = glob.glob(os.path.join(args.input_dir, "*.pdb"))
    if not pdb_files:
        raise FileNotFoundError(f"No pdb files found in {args.input_dir}")

    for pdb_file in pdb_files:
        name = os.path.basename(pdb_file).replace(".pdb", "")
        # check if dcd file exists
        if not os.path.exists(os.path.join(args.input_dir, name + ".dcd")):
            raise FileNotFoundError(f"No dcd file found for {name} in {args.input_dir}")
        if not os.path.exists(os.path.join(args.input_dir, name + ".pkl")):
            raise FileNotFoundError(
                f"No data file found for {name} in {args.input_dir}",
            )
        if not os.path.exists(os.path.join(args.input_dir, name + ".chk")):
            raise FileNotFoundError(
                f"No checkpoint file found for {name} in {args.input_dir}",
            )
        production(name, args.input_dir, args.output_dir)

    logger.info("Processing complete.")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()