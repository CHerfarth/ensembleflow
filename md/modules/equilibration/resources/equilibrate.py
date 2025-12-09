#!/usr/bin/env python3
import pickle
import csv
import os
import argparse
import sys
import pdbfixer
import openmm
from openmm.openmm import VerletIntegrator
from openmm.app import PDBFile, Modeller, ForceField, Simulation


def process_pdb_row(row):
    name = row["name"]
    pdb_path = row["pdb_path"]

    # --- Load PDB and fix it ---
    fixer = pdbfixer.PDBFixer(filename=pdb_path)
    print("Adding missing residues and atoms...")
    fixer.findMissingResidues()
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()

    forcefield = ForceField("amber19/protein.ff19SB.xml", "amber19/tip3p.xml")
    modeller = Modeller(fixer.topology, fixer.positions)
    print("Adding hydrogens and solvent...")
    modeller.addHydrogens(forcefield)
    modeller.addSolvent(
        forcefield,
        model="tip3p",
        padding=12 * openmm.unit.angstrom,
        ionicStrength=0.15 * openmm.unit.molar,
    )
    system = forcefield.createSystem(
        modeller.topology,
        nonbondedMethod=openmm.app.PME,
        nonbondedCutoff=1.0 * openmm.unit.nanometer,
        constraints=openmm.app.HBonds,
    )
    integrator = VerletIntegrator(0.001 * openmm.unit.picoseconds)
    simulation = Simulation(modeller.topology, system, integrator)
    simulation.context.setPositions(modeller.positions)
    print("Minimizing energy...")
    simulation.minimizeEnergy(maxIterations=500)
    print("Saving...")
    positions = simulation.context.getState(positions=True).getPositions()
    PDBFile.writeFile(simulation.topology, positions, open(f"{name}.pdb", "w"))
    print("Done")

    # --- Store data written in input CSV ---
    data = {}
    for key in row:
        data[key] = row[key]
    data_file = f"{name}.pkl"
    with open(data_file, "wb") as f:
        pickle.dump(data, f)


def main():
    parser = argparse.ArgumentParser(
        description="Process a CSV file to mutate and merge chains in PDB files.",
    )

    parser.add_argument(
        "--input_dir",
        help="Path to directory with structs containing system states",
        required=True,
    )
    parser.add_argument(
        "--output_dir",
        help="Directory to save equilibrated systems",
        required=True,
    )
    args = parser.parse_args()
    data_files = glob.glob(os.path.join(args.input_dir, "*.pkl"))
    if not data_files:
            raise FileNotFoundError(f"No data files found in {args.input_dir}")

    for data_file in data_files:
        with open(data_file, "rb") as f:
            data = pickle.load(f)
        equilibrate(data)


    print("\nProcessing complete.")


if __name__ == "__main__":
    main()
