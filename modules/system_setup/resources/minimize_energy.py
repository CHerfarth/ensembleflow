#!/usr/bin/env python3
import argparse
import csv
import logging
import os
import shutil
import sys
import tempfile
import traceback

import openmm
import pdbfixer
import pyrosetta as pr
from mdflow import utils
from mdflow.filenames import CheckpointType, PDBType
from openmm.app import Modeller, PDBFile
from pyrosetta.rosetta.core.kinematics import MoveMap
from pyrosetta.rosetta.protocols.relax import FastRelax
from pyrosetta.rosetta.protocols.simple_moves import AlignChainMover

logger = logging.getLogger(__name__)

pr.init()


def pr_relax(pdb_file, relaxed_pdb_path, config):
    """
    Relaxes a PDB structure using PyRosetta's FastRelax.
    """
    pose = pr.pose_from_pdb(pdb_file)
    start_pose = pose.clone()
    setup_cfg = config["system_setup"]

    mm = MoveMap()
    mm.set_chi(True)
    mm.set_bb(True)
    mm.set_jump(False)

    fr = FastRelax()
    fr.set_scorefxn(pr.get_fa_scorefxn())
    fr.set_movemap(mm)
    fr.max_iter(setup_cfg["fastrelax_max_iter"])
    fr.min_type(setup_cfg["fastrelax_min_type"])
    fr.constrain_relax_to_start_coords(setup_cfg["fastrelax_constrain_to_start"])
    fr.apply(pose)

    aln = AlignChainMover()
    aln.source_chain(0)
    aln.target_chain(0)
    aln.pose(start_pose)
    aln.apply(pose)

    for resid in range(1, pose.total_residue() + 1):
        if pose.residue(resid).is_protein():
            b = start_pose.pdb_info().bfactor(resid, 1)
            for atom_id in range(1, pose.residue(resid).natoms() + 1):
                pose.pdb_info().bfactor(resid, atom_id, b)

    pose.dump_pdb(relaxed_pdb_path)


def process_pdb_row(row, output_base_dir, config):
    """
    Processes a single row from the CSV.
    """
    name = row["name"]
    pdb_path = row["pdb_path"]
    setup_cfg = config["system_setup"]
    shared_cfg = config["shared"]

    temp_dir = os.path.join(output_base_dir, name + "_temp")
    os.makedirs(temp_dir, exist_ok=True)

    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=temp_dir,
    )

    try:
        logger.info(f"========== Starting Processing: {name} ==========")
        logger.info(f"Input PDB: {pdb_path}")
        logger.info(f"Output Directory: {temp_dir}")

        # --- 1_pdbfixer: fix missing residues/atoms ---
        fixer = pdbfixer.PDBFixer(filename=pdb_path)
        utils.write_to_pdb_file(
            system_dir=temp_dir,
            pdb_type=PDBType.ORIGINAL,
            topology=fixer.topology,
            positions=fixer.positions,
        )

        logger.info("Finding and fixing missing residues/atoms...")
        fixer.findMissingResidues()
        fixer.findNonstandardResidues()
        fixer.replaceNonstandardResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        utils.write_to_pdb_file(
            system_dir=temp_dir,
            pdb_type=PDBType.FIXED,
            topology=fixer.topology,
            positions=fixer.positions,
        )

        # --- 2_fastrelax: PyRosetta relaxation ---
        with (
            tempfile.NamedTemporaryFile(delete=False, suffix=".pdb") as temp_pdb,
            tempfile.NamedTemporaryFile(
                delete=False,
                suffix=".pdb",
            ) as relaxed_pdb_file,
        ):
            temp_path = temp_pdb.name
            relaxed_pdb_path = relaxed_pdb_file.name

        logger.info("Writing intermediate PDB for PyRosetta...")
        PDBFile.writeFile(fixer.topology, fixer.positions, temp_path)

        logger.info("Running PyRosetta FastRelax...")
        pr_relax(temp_path, relaxed_pdb_path, config)

        relaxed_pdb = PDBFile(relaxed_pdb_path)

        utils.write_to_pdb_file(
            system_dir=temp_dir,
            pdb_type=PDBType.RELAXED,
            topology=relaxed_pdb.topology,
            positions=relaxed_pdb.positions,
        )

        try:
            os.remove(temp_path)
            os.remove(relaxed_pdb_path)
        except Exception as e:
            logger.warning(f"Temporary file removal failed: {e}")

        # --- 3_solvation: hydrogens + solvent ---
        modeller = Modeller(relaxed_pdb.topology, relaxed_pdb.positions)
        forcefield = utils.get_forcefield()

        logger.info("Adding hydrogens (OpenMM)...")
        modeller.addHydrogens(forcefield)
        utils.write_to_pdb_file(
            system_dir=temp_dir,
            pdb_type=PDBType.WITH_HYDROGENS,
            topology=modeller.topology,
            positions=modeller.positions,
        )
        utils.log_coordinate_stats(modeller.positions, "post-hydrogens", logger)

        logger.info("Adding solvent (OpenMM)...")
        modeller.addSolvent(
            forcefield,
            model=setup_cfg["water_model"],
            padding=setup_cfg["solvation_padding"] * openmm.unit.angstrom,
            ionicStrength=setup_cfg["ionic_strength"] * openmm.unit.molar,
        )
        utils.write_to_pdb_file(
            system_dir=temp_dir,
            pdb_type=PDBType.WITH_SOLVENT,
            topology=modeller.topology,
            positions=modeller.positions,
        )
        utils.log_coordinate_stats(modeller.positions, "post-solvation", logger)
        utils.log_coordinate_stats_prot(
            modeller.positions,
            modeller.topology,
            "post-solvation- protein centroid",
            logger,
        )

        # --- 4_minimization: energy minimization ---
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

        energy_initial = simulation.context.getState(
            getEnergy=True,
        ).getPotentialEnergy()
        logger.info(f"Initial energy: {energy_initial}")

        simulation.minimizeEnergy(maxIterations=setup_cfg["minimization_steps"])

        energy_final = simulation.context.getState(getEnergy=True).getPotentialEnergy()
        logger.info(f"Minimized energy: {energy_final}")

        positions = simulation.context.getState(getPositions=True).getPositions()

        utils.write_to_pdb_file(
            system_dir=temp_dir,
            pdb_type=PDBType.ENERGY_MINIMIZED,
            topology=simulation.topology,
            positions=positions,
        )
        utils.log_coordinate_stats(positions, "post-minimization", logger)

        # --- Store data written in input CSV ---
        system_data = {}
        for key in row:
            system_data[key] = row[key]
        if "ligand_chains" in system_data:
            system_data["ligand_chains"] = utils.parse_chain_field(
                system_data["ligand_chains"],
                "ligand_chains",
            )
        if "receptor_chains" in system_data:
            system_data["receptor_chains"] = utils.parse_chain_field(
                system_data["receptor_chains"],
                "receptor_chains",
            )
        utils.dump_system_data(system_dir=temp_dir, system_data=system_data)

        checkpoint_filepath = utils.get_checkpoint_filepath(
            temp_dir,
            CheckpointType.AFTER_ENERGY_MINIMIZATION,
        )
        simulation.saveCheckpoint(checkpoint_filepath)
        logger.info("Saved minimization checkpoint")

        logger.info(f"========== Completed: {name} ==========")

    except Exception as e:
        logger.error(f"Failed processing {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)
        return temp_dir


def create_system_copies(output_dir, temp_system_dir, config):
    num_trajs = config["system_setup"]["trajs_per_systems"]
    system_data = utils.get_system_data(system_dir=temp_system_dir)
    base_name = system_data["name"]

    system_dir = os.path.join(output_dir, base_name)
    shutil.move(temp_system_dir, system_dir)
    for i in range(num_trajs):
        traj_dir = os.path.join(output_dir, base_name + f"_traj_{i}")
        os.makedirs(traj_dir, exist_ok=True)
        traj_data = dict(system_data)
        traj_data["traj_index"] = i #embed the traj index inside so that it survives organize.py (deterministic numbering based on the original index)
        utils.dump_system_data(system_dir=traj_dir, system_data=traj_data)

    # for i in range(num_trajs):
    #     name = base_name + f"_traj_{i}"
    #     traj_dir = os.path.join(output_dir, name)
    #     shutil.copytree(temp_system_dir, traj_dir, dirs_exist_ok=True)
 
    # shutil.rmtree(temp_system_dir)


def main():
    parser = argparse.ArgumentParser(
        description="Process a CSV file to mutate and merge chains in PDB files.",
    )
    parser.add_argument("--csv_file", help="Path to the input CSV file.", required=True)
    parser.add_argument(
        "--output_dir",
        help="Directory to save preprocessed PDBs and their data",
        required=True,
    )
    parser.add_argument(
        "--mdconfig",
        help="Path to the MD configuration YAML file.",
        required=True,
    )
    args = parser.parse_args()

    config = utils.load_md_config(args.mdconfig)

    if not os.path.exists(args.csv_file):
        logger.error("Input CSV file not found: %s", args.csv_file)

    os.makedirs(args.output_dir, exist_ok=True)

    with open(args.csv_file, encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row in reader:
            temp_system_dir = process_pdb_row(row, args.output_dir, config)
            create_system_copies(args.output_dir, temp_system_dir, config)

    logger.info("All rows processed.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
