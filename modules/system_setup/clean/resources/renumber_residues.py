#!/usr/bin/env python3
import logging
import traceback

import renumbering
from mdflow import utils
from mdflow.filenames import PDBType
from mdflow.step import PipelineStep

logger = logging.getLogger(__name__)


def renumber(system_dir, output_dir, config):
    """ """
    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        logger.info("Renumbering residues ahead of pdb4amber")
        pdb_path = utils.get_pdb_filepath(system_dir, PDBType.PROPKA)
        out_path = utils.get_pdb_filepath(output_dir, PDBType.RENUMBERED)

        mapping = renumbering.renumber_chains_sequential(
            pdb_path,
            out_path,
            logger=logger,
        )

        # Persisted in system_data (not just the sibling CSV) so it
        # survives every later stage - each one round-trips this whole
        # dict via get_system_data/dump_system_data regardless of which
        # keys it actually uses, so anything stored here reaches
        # analysis too, unlike a plain file (only *.pdb files and
        # log.log get carried forward file-by-file at each hop).
        system_data = dict(utils.get_system_data(system_dir))
        system_data["residue_renumber_map"] = mapping
        utils.dump_system_data(output_dir, system_data)

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed processing {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


class RenumberResidues(PipelineStep):
    def check_required_files(self, system_dir, args):
        return utils.system_data_present(system_dir) and utils.pdb_present(
            system_dir,
            pdb_type=PDBType.PROPKA,
        )

    def run(self, system_dir, output_dir, config, args):
        renumber(system_dir, output_dir, config)
        logger.info("Residue renumbering complete.")


if __name__ == "__main__":
    RenumberResidues().execute()
