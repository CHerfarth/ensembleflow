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

STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "ASH", "CYS", "CYM", "CYX", "GLN", "GLU",
    "GLH", "GLY", "HIS", "HID", "HIE", "HIP", "ILE", "LEU", "LYS", "LYN",
    "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}
TERMINAL_OXYGENS = {"OXT", "OT", "OT1", "OT2"}


def find_unresolved_termini(topology):
    """
    Biskit-style heuristic: a chain's first protein residue is an
    unresolved N-terminus if its PDB residue number is > 1 (implying
    upstream residues exist in the real protein but aren't in this
    structure); its last protein residue is an unresolved C-terminus if it
    carries no terminal carboxylate oxygen (OXT/OT/OT1/OT2). This is a
    guess based on numbering/atom presence, not certainty - it flags
    likely truncated constructs, not genuine biological chain ends vs.
    fragment boundaries.
    """
    cap_n, cap_c = [], []

    for chain in topology.chains():
        protein_residues = [
            r for r in chain.residues() if r.name.upper() in STANDARD_AA
        ]
        if not protein_residues:
            continue

        first = protein_residues[0]
        if first.name.upper() != "ACE":
            try:
                if int(first.id) > 1:
                    cap_n.append((chain.id, first))
            except ValueError:
                pass

        last = protein_residues[-1]
        if last.name.upper() != "NME":
            atom_names = {a.name for a in last.atoms()}
            if not (atom_names & TERMINAL_OXYGENS):
                cap_c.append((chain.id, last))

    return cap_n, cap_c


def cap_termini(system_dir, output_dir, config):
    """ """
    file_handler = utils.add_system_specific_logger(
        logger=logger, system_dir=output_dir,
    )

    try:
        fixed_pdb_path = utils.get_pdb_filepath(system_dir, PDBType.FIXED)
        capped_pdb_path = utils.get_pdb_filepath(output_dir, PDBType.CAPPED)

        fixed_pdb = PDBFile(fixed_pdb_path)
        cap_n, cap_c = find_unresolved_termini(fixed_pdb.topology)

        if not cap_n and not cap_c:
            logger.info(
                "No unresolved termini detected; carrying structure forward unchanged.",
            )
            shutil.copy2(fixed_pdb_path, capped_pdb_path)
            return

        pose = pr.pose_from_pdb(fixed_pdb_path)
        pdb_info = pose.pdb_info()

        for chain_id, residue in cap_n:
            resid = pdb_info.pdb2pose(chain_id, int(residue.id))
            if resid == 0:
                logger.warning(
                    f"Could not map N-terminus chain {chain_id} residue "
                    f"{residue.id} to pose; skipping cap",
                )
                continue
            logger.info(
                f"Capping N-terminus (ACE): chain {chain_id} residue {residue.id}",
            )
            add_variant_type_to_pose_residue(
                pose, VariantType.ACETYLATED_NTERMINUS_VARIANT, resid,
            )

        for chain_id, residue in cap_c:
            resid = pdb_info.pdb2pose(chain_id, int(residue.id))
            if resid == 0:
                logger.warning(
                    f"Could not map C-terminus chain {chain_id} residue "
                    f"{residue.id} to pose; skipping cap",
                )
                continue
            logger.info(
                f"Capping C-terminus (NME): chain {chain_id} residue {residue.id}",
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
