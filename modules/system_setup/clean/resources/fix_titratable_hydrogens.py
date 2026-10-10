#!/usr/bin/env python3
"""
Fixes up LYN/CYM/HIP residues in the pdb4amber --reduce output, run
immediately after `pdb4amber ... --reduce` in the `clean` process (see
main.nf) and before tleap ever sees the file.

protonation.py deliberately leaves LYS->LYN and CYS->CYM renamed instead
of applied - it lets --reduce fully protonate those residues as plain
LYS/CYS (which it does correctly), then this script removes exactly the
one hydrogen that distinguishes the PROPKA-assigned variant and renames
the residue. See utils.fix_titratable_hydrogens() for why this has to
happen after --reduce rather than before it, like ASH/GLH.

HIS with a PROPKA pKa above the target pH is renamed HIP here too, after
reduce has chosen the ring flip. PROPKA's residue keys are translated to
pdb4amber's renumbered residues by file order against the PDB PROPKA ran
on (03_post_fast_relax).
"""

import argparse
import logging
import sys
import traceback

from mdflow import utils
from mdflow.filenames import PDBType

logger = logging.getLogger(__name__)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--system_dir",
        help=(
            "Directory containing system_data.pkl (for propka_variants) "
            "and the pdb4amber --reduce output to fix in place."
        ),
        required=True,
    )
    args = parser.parse_args()

    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=args.system_dir,
    )

    try:
        system_data = utils.get_system_data(args.system_dir)
        propka_variants = system_data.get("propka_variants", {})

        reduced_pdb_path = utils.get_pdb_filepath(args.system_dir, PDBType.REDUCED)
        residue_map = utils.map_residues_by_order(
            utils.get_pdb_filepath(args.system_dir, PDBType.RELAXED),
            reduced_pdb_path,
        )
        utils.fix_titratable_hydrogens(
            reduced_pdb_path,
            propka_variants,
            residue_map=residue_map,
            logger=logger,
        )

        logger.info("Titratable-hydrogen fixup complete.")

    except Exception as e:
        name = utils.get_system_data(args.system_dir)["name"]
        logger.error(f"Failed fixing titratable hydrogens for {name}: {e}")
        logger.error(traceback.format_exc())
        raise

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
