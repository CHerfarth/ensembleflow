#!/usr/bin/env python3
import argparse
import csv
import logging
import os
import pickle
import shutil
import sys
import tempfile
import traceback
import json


import numpy as np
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

TEMP_NAME = "temp"


def pr_relax(pdb_file, relaxed_pdb_path, config):
    """
    Relaxes a PDB structure using PyRosetta's FastRelax.
    """
    setup_cfg = config["system_setup"]

    pose = pr.pose_from_pdb(pdb_file)
    """start_pose = pose.clone()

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
                pose.pdb_info().bfactor(resid, atom_id, b)"""

    pose.dump_pdb(relaxed_pdb_path)


def write_checkpoint(topology, positions, path, label, logger):
    """Helper to write a checkpoint PDB and log it."""
    with open(path, "w") as f:
        PDBFile.writeFile(topology, positions, f)
    logger.info(f"[CHECKPOINT] {label} -> {path}")

###newly added 
def log_coordinate_stats(positions, label, logger): #adding this function to log coordinate stats at each checkpoint, i suspect the coordinate shifts are happening during solvation and minimization, so this will help us track that
    coords = np.array([[v.x, v.y, v.z] for v in positions.value_in_unit(openmm.unit.nanometer)])
    centroid = coords.mean(axis=0)
    logger.info(f"[COORDS] {label}")
    logger.info(f"  centroid (nm): {centroid}")
    logger.info(f"  min (nm): {coords.min(axis=0)}")
    logger.info(f"  max (nm): {coords.max(axis=0)}")
    logger.info(f"  range (nm): {coords.max(axis=0) - coords.min(axis=0)}")


def log_coordinate_stats_prot(positions, topology, label, logger):
    import numpy as np
    coords = np.array([
        [v.x, v.y, v.z]
        for v in positions.value_in_unit(openmm.unit.nanometer)
    ])
    # only protein atoms for centroid
    protein_indices = [
        atom.index for atom in topology.atoms()
        if atom.residue.name not in ("HOH", "WAT", "NA", "CL")
        and atom.element is not None
    ]
    protein_coords = coords[protein_indices]
    centroid = protein_coords.mean(axis=0)
    box = topology.getPeriodicBoxVectors()

    logger.info(f"[COORDS] {label}")
    logger.info(f"  protein centroid (nm): {np.round(centroid, 3)}")
    logger.info(f"  protein coord range (nm): {np.round(protein_coords.min(axis=0), 3)} to {np.round(protein_coords.max(axis=0), 3)}")
    logger.info(f"  box vectors (nm): {box}")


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
    # --- directory structure ---
    output_dir = os.path.join(output_base_dir, name)
    dir_0_raw        = os.path.join(output_dir, "0_raw")
    dir_1_pdbfixer   = os.path.join(output_dir, "1_pdbfixer")
    dir_2_fastrelax  = os.path.join(output_dir, "2_fastrelax")
    dir_3_solvation  = os.path.join(output_dir, "3_solvation")
    dir_4_minimized  = os.path.join(output_dir, "4_minimization")
    for d in [output_dir, dir_0_raw, dir_1_pdbfixer, dir_2_fastrelax, dir_3_solvation, dir_4_minimized]:
        os.makedirs(d, exist_ok=True)

    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=temp_dir,
    )

    try:
        logger.info(f"========== Starting Processing: {name} ==========")
        logger.info(f"Input PDB: {pdb_path}")
        logger.info(f"Output Directory: {temp_dir}")

        # --- 0_raw: copy input PDB ---
        import shutil
        shutil.copy(pdb_path, os.path.join(dir_0_raw, f"{name}_input.pdb"))
        logger.info(f"[0_raw] Copied input PDB")

        # --- 1_pdbfixer: fix missing residues/atoms ---
        fixer = pdbfixer.PDBFixer(filename=pdb_path)
        logger.info("Finding and fixing missing residues/atoms...")
        fixer.findMissingResidues()
        fixer.findNonstandardResidues()
        fixer.replaceNonstandardResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()

        write_checkpoint(
            fixer.topology,
            fixer.positions,
            os.path.join(dir_1_pdbfixer, f"1_m_{name}_fixed.pdb"),
            "After PDBFixer",
            logger,
        )

        # --- 2_fastrelax: PyRosetta relaxation ---
        with (
            tempfile.NamedTemporaryFile(delete=False, suffix=".pdb") as temp_pdb,
            tempfile.NamedTemporaryFile(delete=False, suffix=".pdb") as relaxed_pdb_file,
        ):
            temp_path = temp_pdb.name
            relaxed_pdb_path = relaxed_pdb_file.name

        logger.info("Writing intermediate PDB for PyRosetta...")
        PDBFile.writeFile(fixer.topology, fixer.positions, temp_path)

        logger.info("Running PyRosetta FastRelax...")
        pr_relax(temp_path, relaxed_pdb_path, config)

        relaxed_pdb = PDBFile(relaxed_pdb_path)

        write_checkpoint(
            relaxed_pdb.topology,
            relaxed_pdb.positions,
            os.path.join(dir_2_fastrelax, f"2_m_{name}_relaxed.pdb"),
            "After FastRelax",
            logger,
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

        write_checkpoint(
            modeller.topology,
            modeller.positions,
            os.path.join(dir_3_solvation, f"3_m_{name}_hydrogens.pdb"),
            "After addHydrogens",
            logger,
        )
      
        log_coordinate_stats(modeller.positions, "post-hydrogens", logger)

        logger.info("Adding solvent (OpenMM)...")
        modeller.addSolvent(
            forcefield,
            model=setup_cfg["water_model"],
            padding=setup_cfg["solvation_padding"] * openmm.unit.angstrom,
            ionicStrength=setup_cfg["ionic_strength"] * openmm.unit.molar,
        )

        write_checkpoint(
            modeller.topology,
            modeller.positions,
            os.path.join(dir_3_solvation, f"4_m_{name}_solvated.pdb"),
            "After addSolvent",
            logger,
        )
        log_coordinate_stats(modeller.positions, "post-solvation", logger)
        log_coordinate_stats_prot(modeller.positions,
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
         
        #added this to ensure its on CUDA (changes int he main.nf file)
        platform = simulation.context.getPlatform()
        logger.info(f"OpenMM platform: {platform.getName()}")
        # should now say CUDA, not CPU

        logger.info("Minimizing energy...")
        energy_initial = simulation.context.getState(getEnergy=True).getPotentialEnergy()
        logger.info(f"Initial energy: {energy_initial}")

        # simulation.minimizeEnergy(maxIterations=setup_cfg["minimization_steps"])

        energy_final = simulation.context.getState(getEnergy=True).getPotentialEnergy()
        logger.info(f"Minimized energy: {energy_final}")

        positions = simulation.context.getState(getPositions=True).getPositions()

        write_checkpoint(
            simulation.topology,
            positions,
            os.path.join(dir_4_minimized, f"5_m_{name}_minimized.pdb"),
            "After minimization",
            logger,
        )
        log_coordinate_stats(positions, "post-minimization", logger)
        



        # # i added this .......#commented out since its the same thing as 5_m
        # write_checkpoint(
        #     simulation.topology,
        #     positions,
        #     os.path.join(dir_4_minimized, f"6_m_{name}_final_copy.pdb"),
        #     "Final pdb save structure (copy)",
        #     logger,
        # ) #this is just a copy to keep the directory structure consistent, the final PDB is saved below at the top level of output_dir
        # #.......




        # --- final PDB at top level ---
        logger.info("Saving final PDB...")
        positions = simulation.context.getState(positions=True).getPositions()
        output_pdb_path = utils.get_energy_minimized_pdb_filepath(temp_dir)
        with open(output_pdb_path, "w") as f:
            PDBFile.writeFile(simulation.topology, positions, f)

        # --- Store data written in input CSV ---
        system_data = {}
        for key in row:
            system_data[key] = row[key]

        # --- Save all data to pickle ---
        utils.dump_system_data(system_dir=temp_dir, system_data=system_data)

        output_pdb_path = os.path.join(output_dir, f"{name}.pdb")
        with open(output_pdb_path, "w") as f:
            PDBFile.writeFile(simulation.topology, positions, f)

        #TRYING WO BOX ENF AND SAVE CHECKPOINT
        # save checkpoint after minimization
        simulation.saveCheckpoint(os.path.join(output_dir, f"{name}.chk"))
        logger.info("Saved minimization checkpoint")

        # # #CHANGES FOR THE FIX I DID ######## (THE ABOVE IS REPLACED (UNCOMMENT IT AND COMMENT BELOW TO UNDO))
        # # --- Final PDB at top level (centered + chains clustered) ---
        # logger.info("Saving final PDB...")
        # box_vectors = simulation.context.getState().getPeriodicBoxVectors()
        # box_len = box_vectors[0][0].value_in_unit(openmm.unit.nanometer)

        # pos_nm = np.array([[p.x, p.y, p.z] for p in positions])

        # # get per-chain heavy atom indices (protein only)
        # chain_atoms = {}
        # for atom in simulation.topology.atoms():
        #     if atom.residue.name not in ("HOH", "WAT", "NA", "CL") \
        #     and atom.element is not None \
        #     and atom.element.symbol != "H":
        #         cid = atom.residue.chain.id
        #         if cid not in chain_atoms:
        #             chain_atoms[cid] = []
        #         chain_atoms[cid].append(atom.index)

        # chains = list(chain_atoms.keys())
        # logger.info(f"Protein chains found: {chains}")

        # # Step 1: bring all chains to nearest periodic image of chain A
        # ref_indices = chain_atoms[chains[0]]
        # com_ref = pos_nm[ref_indices].mean(axis=0)
        # for cid in chains[1:]:
        #     indices = chain_atoms[cid]
        #     com = pos_nm[indices].mean(axis=0)
        #     diff = com - com_ref
        #     diff -= np.round(diff / box_len) * box_len  # minimum image convention
        #     shift = (com_ref + diff) - com
        #     pos_nm[indices] += shift
        #     logger.info(f"Chain {cid}: shifted by {shift} nm to cluster with chain {chains[0]}")

        # # Step 2: center entire complex in box
        # all_protein_indices = [i for idx in chain_atoms.values() for i in idx]
        # protein_center = pos_nm[all_protein_indices].mean(axis=0)
        # box_center = np.array([box_len / 2, box_len / 2, box_len / 2])
        # shift_all = box_center - protein_center
        # pos_nm += shift_all
        # logger.info(f"Centered complex: shifted all atoms by {shift_all} nm")

        # # Step 3: verify chain positions
        # for cid, indices in chain_atoms.items():
        #     com = pos_nm[indices].mean(axis=0)
        #     logger.info(f"Chain {cid} center after centering: {com} nm")

        # # Step 4: write corrected positions
        # positions_shifted = [openmm.Vec3(*pos_nm[i]) for i in range(len(pos_nm))] * openmm.unit.nanometer
        # output_pdb_path = os.path.join(output_dir, f"{name}.pdb")
        # with open(output_pdb_path, "w") as f:
        #     PDBFile.writeFile(simulation.topology, positions_shifted, f)

        # # ########### END of the change ######

        # --- Store CSV data ---
        complex_data = {key: row[key] for key in row}

        if "ligand_chains" in complex_data:
            complex_data["ligand_chains"] = _parse_chain_field(
                complex_data["ligand_chains"], "ligand_chains"
            )
        if "receptor_chains" in complex_data:
            complex_data["receptor_chains"] = _parse_chain_field(
                complex_data["receptor_chains"], "receptor_chains"
            )

        data_file = os.path.join(output_dir, f"{name}.pkl")
        with open(data_file, "wb") as f:
            pickle.dump(complex_data, f)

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

    for i in range(num_trajs):
        name = base_name + f"_traj_{i}"
        traj_dir = os.path.join(output_dir, name)
        shutil.copytree(temp_system_dir, traj_dir, dirs_exist_ok=True)

    shutil.rmtree(temp_system_dir)


def _parse_chain_field(value, field_name):
    """
    Normalize ligand_chains / receptor_chains from CSV into a Python list of strings.
    """
    if value is None:
        return []
    if isinstance(value, list):
        return [str(x).strip() for x in value if str(x).strip()]
    if not isinstance(value, str):
        return [str(value).strip()] if str(value).strip() else []
    s = value.strip()
    if not s:
        return []
    if s.startswith("[") and s.endswith("]"):
        try:
            parsed = json.loads(s)
        except json.JSONDecodeError as e:
            raise ValueError(f"Failed to parse {field_name} as JSON list: {value}") from e
        if isinstance(parsed, list):
            return [str(x).strip() for x in parsed if str(x).strip()]
        return [str(parsed).strip()] if str(parsed).strip() else []
    return [s]


def main():
    parser = argparse.ArgumentParser(
        description="Process a CSV file to mutate and merge chains in PDB files.",
    )
    parser.add_argument("--csv_file", help="Path to the input CSV file.", required=True)
    parser.add_argument("--output_dir", help="Directory to save preprocessed PDBs and their data", required=True)
    parser.add_argument("--mdconfig", help="Path to the MD configuration YAML file.", required=True)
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