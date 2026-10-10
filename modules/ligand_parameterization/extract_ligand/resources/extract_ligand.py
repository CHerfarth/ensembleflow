#!/usr/bin/env python3
"""
Pulls one small-molecule ligand residue's HETATM records out of the
original, untouched input PDB - ahead of the GAFF2/antechamber track.

Deliberately reads PDBType.ORIGINAL rather than any protein-track output:
fix_pdb.py strips this residue out before PDBFixer ever runs (see
strip_hetatm_residue in mdflow.utils), so the protein track is not a valid
source for it once that step has run.

Systems without a `ligand_resname` set just pass through with
system_data["has_ligand"] = False - this module is a no-op for protein-only
rows, matching how run_fastrelax etc. gate optional steps via config/CSV
rather than every row needing every column.
"""

import logging
import traceback

import ligand_extract
from mdflow import utils
from mdflow.filenames import LigandPDBType, PDBType
from mdflow.step import PipelineStep

logger = logging.getLogger(__name__)


def extract_ligand(system_dir, output_dir, config):
    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        system_data = utils.get_system_data(system_dir)
        resname = system_data.get("ligand_resname")

        if not resname:
            logger.info("No ligand_resname set for this system; nothing to extract.")
            system_data["has_ligand"] = False
            utils.dump_system_data(output_dir, system_data)
            return

        original_pdb_path = utils.get_pdb_filepath(system_dir, PDBType.ORIGINAL)
        raw_ligand_path = utils.get_ligand_pdb_filepath(output_dir, LigandPDBType.RAW)

        n_instances = ligand_extract.extract_hetatm_residue(
            original_pdb_path,
            resname,
            raw_ligand_path,
            logger=logger,
        )
        if n_instances == 0:
            raise ValueError(
                f"No HETATM records found for ligand_resname={resname!r} in "
                f"{original_pdb_path}",
            )

        logger.info(
            f"Extracted ligand {resname!r} ({n_instances} residue instance(s) "
            f"found in the input) -> {raw_ligand_path}",
        )
        system_data["has_ligand"] = True
        utils.dump_system_data(output_dir, system_data)

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed extracting ligand for {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


class ExtractLigand(PipelineStep):
    def run(self, system_dir, output_dir, config, args):
        extract_ligand(system_dir, output_dir, config)
        logger.info("Ligand extraction complete.")


if __name__ == "__main__":
    ExtractLigand().execute()
