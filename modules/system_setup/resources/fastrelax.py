#!/usr/bin/env python3
import argparse
import logging
import os
import sys
import tempfile
import traceback

import pyrosetta as pr
from mdflow import utils
from mdflow.filenames import PDBType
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


def fastrelax(system_dir, output_dir, config):
    """ """
    shared_cfg = config["shared"]

    file_handler = utils.add_system_specific_logger(
        logger=logger, system_dir=output_dir,
    )

    try:
        with (
            tempfile.NamedTemporaryFile(
                delete=False, suffix=".pdb",
            ) as relaxed_pdb_file,
        ):
            relaxed_pdb_path = relaxed_pdb_file.name

<<<<<<< HEAD
        capped_pdb_path = utils.get_pdb_filepath(system_dir, PDBType.CAPPED)
        logger.info("Running PyRosetta FastRelax...")
        pr_relax(capped_pdb_path, relaxed_pdb_path, config)
=======
        fixed_pdb_path = utils.get_pdb_filepath(system_dir, PDBType.FIXED)
        logger.info("Running PyRosetta FastRelax...")
        pr_relax(fixed_pdb_path, relaxed_pdb_path, config)
>>>>>>> main

        relaxed_pdb = PDBFile(relaxed_pdb_path)

        # PyRosetta poses are all-atom; strip the hydrogens it built (its own
        # geometry/naming, not AMBER's) so downstream steps (PROPKA, then
        # pdb4amber --reduce) see a heavy-atom-only structure, same as if
        # FastRelax had been skipped entirely.
        modeller = Modeller(relaxed_pdb.topology, relaxed_pdb.positions)
        hydrogens = [
            atom
            for atom in modeller.topology.atoms()
            if atom.element is not None and atom.element.symbol == "H"
        ]
        if hydrogens:
            logger.info(f"Stripping {len(hydrogens)} hydrogens added by FastRelax...")
            modeller.delete(hydrogens)

        utils.write_to_pdb_file(
            system_dir=output_dir,
            pdb_type=PDBType.RELAXED,
            topology=modeller.topology,
            positions=modeller.positions,
        )

        try:
            os.remove(relaxed_pdb_path)
        except Exception as e:
            logger.warning(f"Temporary file removal failed: {e}")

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

    if not utils.system_data_present(args.system_dir) or not utils.pdb_present(
        args.system_dir,
<<<<<<< HEAD
        pdb_type=PDBType.CAPPED,
=======
        pdb_type=PDBType.FIXED,
>>>>>>> main
    ):
        logger.warning("Skipping, since missing required files!")
        return

    fastrelax(args.system_dir, args.output_dir, config)

    logger.info("FastRelax complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
