#!/usr/bin/env python3
import argparse
import csv
import logging
import os
import pickle
import tempfile

import openmm
import pdbfixer
import pyrosetta as pr
from mdflow import utils
from openmm.app import Modeller, PDBFile
from pyrosetta.rosetta.core.kinematics import MoveMap
from pyrosetta.rosetta.protocols.relax import FastRelax
from pyrosetta.rosetta.protocols.simple_moves import AlignChainMover

logger = logging.getLogger(__name__)
pr.init()


def pr_relax(pdb_file, relaxed_pdb_path):
    pose = pr.pose_from_pdb(pdb_file)
    start_pose = pose.clone()

    mm = MoveMap()
    mm.set_chi(True)
    mm.set_bb(True)
    mm.set_jump(False)

    fr = FastRelax()
    fr.set_scorefxn(pr.get_fa_scorefxn())
    fr.set_movemap(mm)
    fr.max_iter(200)
    fr.min_type("lbfgs_armijo_nonmonotone")
    fr.constrain_relax_to_start_coords(True)
    fr.apply(pose)

    # Align to starting pose (chain 1 by index)
    aln = AlignChainMover()
    aln.source_chain(0)
    aln.target_chain(0)
    aln.pose(start_pose)
    aln.apply(pose)

    # copy B factors
    for resid in range(1, pose.total_residue() + 1):
        if pose.residue(resid).is_protein():
            b = start_pose.pdb_info().bfactor(resid, 1)
            for atom_id in range(1, pose.residue(resid).natoms() + 1):
                pose.pdb_info().bfactor(resid, atom_id, b)

    pose.dump_pdb(relaxed_pdb_path)


def process_pdb_row(row, output_dir):
    name = row["name"]
    pdb_path = row["pdb_path"]

    # create subdirectory for each complex
    output_dir = os.path.join(output_dir, name)
    os.makedirs(output_dir, exist_ok=True)

    # --- Load PDB and fix it ---
    fixer = pdbfixer.PDBFixer(filename=pdb_path)
    logger.info("Adding missing residues and atoms...")
    fixer.findMissingResidues()
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    # --- Relax the structure using PyRosetta ---
    with (
        tempfile.NamedTemporaryFile(delete=False) as temp_pdb,
        tempfile.NamedTemporaryFile(delete=False) as relaxed_pdb,
    ):
        temp_path = temp_pdb.name
        relaxed_pdb_path = relaxed_pdb.name
    PDBFile.writeFile(fixer.topology, fixer.positions, temp_path)
    pr_relax(temp_path, relaxed_pdb_path)
    relaxed_pdb = PDBFile(relaxed_pdb_path)
    try:
        os.remove(temp_path)
        os.remove(relaxed_pdb_path)
    except Exception as e:
        logger.warning("Temporary file removal failed: %s", e)

    # --- Add hydrogens and solvent using OpenMM ---
    modeller = Modeller(relaxed_pdb.topology, relaxed_pdb.positions)
    # modeller = Modeller(fixer.topology, fixer.positions)
    forcefield = utils.get_forcefield()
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
    simulation.minimizeEnergy(maxIterations=500)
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
