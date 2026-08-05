#!/usr/bin/env python3
import argparse
import logging
import os
import shutil
import sys
import traceback

import pyrosetta as pr
from mdflow import utils
from mdflow.filenames import PDBType
from openmm.app import Modeller, PDBFile
from pyrosetta.rosetta.core.chemical import VariantType
from pyrosetta.rosetta.core.pose import add_variant_type_to_pose_residue

logger = logging.getLogger(__name__)
pr.init()


def cap_termini(system_dir, output_dir, config):
    """ """
    file_handler = utils.add_system_specific_logger(
        logger=logger, system_dir=output_dir,
    )

    try:
        fixed_pdb_path = utils.get_pdb_filepath(system_dir, PDBType.FIXED)
        capped_pdb_path = utils.get_pdb_filepath(output_dir, PDBType.CAPPED)

        # The decision (comparing each chain's first/last present residue
        # against SEQRES's first/last entry, or a future explicit override)
        # is made once, in fix_pdb.py - before addMissingAtoms(), since
        # that's also where automatic OXT-completion has to be suppressed
        # for whatever gets flagged here. This step just applies the
        # recorded decision, it doesn't re-derive it.
        system_data = utils.get_system_data(system_dir)
        termini_to_cap = system_data.get("termini_to_cap") or []

        if not termini_to_cap:
            logger.info(
                "No unresolved termini flagged; carrying structure forward unchanged.",
            )
            shutil.copy2(fixed_pdb_path, capped_pdb_path)
            return

        pose = pr.pose_from_pdb(fixed_pdb_path)
        pdb_info = pose.pdb_info()

        for chain_id, residue_number, terminus in termini_to_cap:
            resid = pdb_info.pdb2pose(chain_id, int(residue_number))
            if resid == 0:
                logger.warning(
                    f"Could not map {terminus}-terminus chain {chain_id} residue "
                    f"{residue_number} to pose; skipping cap",
                )
                continue
            if terminus == "N":
                logger.info(
                    f"Capping N-terminus (ACE): chain {chain_id} residue {residue_number}",
                )
                add_variant_type_to_pose_residue(
                    pose, VariantType.ACETYLATED_NTERMINUS_VARIANT, resid,
                )
            elif terminus == "C":
                logger.info(
                    f"Capping C-terminus (NME): chain {chain_id} residue {residue_number}",
                )
                add_variant_type_to_pose_residue(
                    pose, VariantType.METHYLATED_CTERMINUS_VARIANT, resid,
                )

        pose.dump_pdb(capped_pdb_path)

        # Rosetta poses are all-atom; strip back to heavy-atom-only, same
        # as fastrelax.py, so downstream steps see a consistent structure
        # regardless of which path (capped or not) produced it.
        capped_pdb = PDBFile(capped_pdb_path)
        modeller = Modeller(capped_pdb.topology, capped_pdb.positions)
        hydrogens = [
            atom
            for atom in modeller.topology.atoms()
            if atom.element is not None and atom.element.symbol == "H"
        ]
        if hydrogens:
            modeller.delete(hydrogens)

        utils.write_to_pdb_file(
            system_dir=output_dir,
            pdb_type=PDBType.CAPPED,
            topology=modeller.topology,
            positions=modeller.positions,
        )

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
        pdb_type=PDBType.FIXED,
    ):
        logger.warning("Skipping, since missing required files!")
        return

    cap_termini(args.system_dir, args.output_dir, config)

    logger.info("Terminus capping complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
