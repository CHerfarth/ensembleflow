#!/usr/bin/env python3
import argparse
import csv
import logging
import os
import pickle

import openmm
import pdbfixer
from mdflow import utils
from openmm.app import Modeller, PDBFile

logger = logging.getLogger(__name__)


def process_pdb_row(row, output_dir):
    name = row["name"]
    pdb_path = row["pdb_path"]

    # --- Load PDB and fix it ---
    fixer = pdbfixer.PDBFixer(filename=pdb_path)
    logger.info("Adding missing residues and atoms...")
    fixer.findMissingResidues()
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()

    forcefield = utils.get_forcefield()
    modeller = Modeller(fixer.topology, fixer.positions)
    logger.info("Adding hydrogens and solvent...")
    modeller.addHydrogens(forcefield)
    modeller.addSolvent(
        forcefield,
        model="tip3p",
        padding=12 * openmm.unit.angstrom,
        ionicStrength=0.15 * openmm.unit.molar,
    )
    simulation, system, integrator = utils.simulation_startup(
        modeller.topology,
        modeller.positions,
    )
    logger.info("Minimizing energy...")
    # simulation.minimizeEnergy(maxIterations=500)
    logger.info("Saving...")
    positions = simulation.context.getState(positions=True).getPositions()
    pdb_path = os.path.join(output_dir, f"{name}.pdb")
    with open(pdb_path, "w") as f:
        PDBFile.writeFile(simulation.topology, positions, f)
    logger.info("Done")

    # --- Store data written in input CSV ---
    complex_data = {}
    for key in row:
        complex_data[key] = row[key]
    # --- Save all data to pickle ---
    data_file = os.path.join(output_dir, f"{name}.pkl")
    with open(data_file, "wb") as f:
        pickle.dump(complex_data, f)
    # --- Save dummy checkpoint and traj file ---
    checkpoint_file = os.path.join(output_dir, f"{name}.chk")
    simulation.saveCheckpoint(checkpoint_file)
    traj_file = os.path.join(output_dir, f"{name}.dcd")
    with open(traj_file, "w") as f:
        pass  # create empty file


def main():
    parser = argparse.ArgumentParser(
        description="Process a CSV file to mutate and merge chains in PDB files.",
    )

    parser.add_argument(
        "--csv_file",
        help="Path to the input CSV file.",
        required=True,
    )
    parser.add_argument(
        "--output_dir",
        help="Directory to save preprocessed PDBs and their data",
        required=True,
    )
    args = parser.parse_args()

    if not os.path.exists(args.csv_file):
        logger.error("Input CSV file not found: %s", args.csv_file)
        raise FileNotFoundError(f"Input CSV file not found: {args.csv_file}")

    # Create output directory if it doesn't exist
    os.makedirs(args.output_dir, exist_ok=True)

    # Process the CSV
    with open(args.csv_file, encoding="utf-8-sig") as f:
        # Use DictReader to read columns by header name
        reader = csv.DictReader(f)
        for row in reader:
            process_pdb_row(row, args.output_dir)

    logger.info("Processing complete.")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
