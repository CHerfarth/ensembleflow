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
        print(f"Error: Input CSV file not found: {args.csv_file}", file=sys.stderr)
        raise FileNotFoundError(f"Input CSV file not found: {args.csv_file}")

    # Create output directory if it doesn't exist
    os.makedirs(args.output_dir, exist_ok=True)

    # Process the CSV
    with open(args.csv_file, mode="r", encoding="utf-8-sig") as f:
        # Use DictReader to read columns by header name
        reader = csv.DictReader(f)
        for row in reader:
            process_pdb_row(row)

    print("\nProcessing complete.")


if __name__ == "__main__":
    main()
