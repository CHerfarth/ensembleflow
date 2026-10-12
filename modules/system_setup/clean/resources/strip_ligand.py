#!/usr/bin/env python3
import logging
import shutil
import traceback

from mdflow import utils
from mdflow.filenames import PDBType
from mdflow.step import PipelineStep

logger = logging.getLogger(__name__)


def strip_ligand(system_dir, output_dir, config):
    """
    Removes the ligand from the protonated PDB right before pdb4amber.
    It stays in through reduce and PROPKA so binding-site residues see it;
    tleap then loads the separately parameterized copy and appends it after
    the protein, so pdb4amber's output must not contain it - the residue
    order of 05_pdb4amber.pdb has to match the prmtop for chain-info
    recovery (ParmEd addPDB matches residues by position).
    """
    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        propka_path = utils.get_pdb_filepath(system_dir, PDBType.PROPKA)
        stripped_path = utils.get_pdb_filepath(output_dir, PDBType.LIGAND_STRIPPED)
        ligand_resname = utils.get_system_data(system_dir).get("ligand_resname")

        if not ligand_resname:
            logger.info("No ligand declared; nothing to strip before pdb4amber")
            shutil.copy2(propka_path, stripped_path)
            return

        with open(propka_path) as f:
            kept, removed = utils.split_residue_lines(f.readlines(), ligand_resname)
        if not removed:
            raise ValueError(
                f"ligand_resname={ligand_resname!r} is declared but has no atoms "
                f"in {propka_path} - it was lost before protonation",
            )
        with open(stripped_path, "w") as f:
            f.writelines(kept)
        logger.info(
            f"Stripped ligand {ligand_resname!r} ({len(removed)} heavy atoms) "
            "before pdb4amber; tleap adds the parameterized copy",
        )

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed processing {name}: {e}")
        logger.error(traceback.format_exc())
        raise

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


class StripLigand(PipelineStep):
    def check_required_files(self, system_dir, args):
        return utils.system_data_present(system_dir) and utils.pdb_present(
            system_dir,
            pdb_type=PDBType.PROPKA,
        )

    def run(self, system_dir, output_dir, config, args):
        strip_ligand(system_dir, output_dir, config)


if __name__ == "__main__":
    StripLigand().execute()
