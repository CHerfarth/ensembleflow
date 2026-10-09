#!/usr/bin/env python3
import logging
import os
import tempfile
import traceback

import pyrosetta as pr
from mdflow import utils
from mdflow.filenames import PDBType
from mdflow.step import PipelineStep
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
        logger=logger,
        system_dir=output_dir,
    )

    try:
        with (
            tempfile.NamedTemporaryFile(
                delete=False,
                suffix=".pdb",
            ) as relaxed_pdb_file,
        ):
            relaxed_pdb_path = relaxed_pdb_file.name

        capped_pdb_path = utils.get_pdb_filepath(system_dir, PDBType.CAPPED)
        logger.info("Running PyRosetta FastRelax...")
        pr_relax(capped_pdb_path, relaxed_pdb_path, config)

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


class FastRelax(PipelineStep):
    def check_required_files(self, system_dir, args):
        return utils.system_data_present(system_dir) and utils.pdb_present(
            system_dir, pdb_type=PDBType.CAPPED,
        )

    def run(self, system_dir, output_dir, config, args):
        fastrelax(system_dir, output_dir, config)
        logger.info("FastRelax complete.")


if __name__ == "__main__":
    FastRelax().execute()
