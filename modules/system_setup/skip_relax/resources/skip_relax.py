#!/usr/bin/env python3
import logging
import shutil
import traceback

from ensembleflow import utils
from ensembleflow.filenames import PDBType
from ensembleflow.step import PipelineStep

logger = logging.getLogger(__name__)


def skip_relax(system_dir, output_dir, config):
    """Passthrough used when FastRelax is disabled: carries the capped PDB
    forward unchanged as the RELAXED PDB, so downstream steps (PROPKA
    protonation) don't need to know whether FastRelax ran."""
    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        logger.info("FastRelax disabled, carrying capped PDB forward unchanged...")
        capped_pdb_path = utils.get_pdb_filepath(system_dir, PDBType.CAPPED)
        relaxed_pdb_path = utils.get_pdb_filepath(output_dir, PDBType.RELAXED)
        shutil.copy2(capped_pdb_path, relaxed_pdb_path)

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed processing {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


class SkipRelax(PipelineStep):
    def check_required_files(self, system_dir, args):
        return utils.system_data_present(system_dir) and utils.pdb_present(
            system_dir,
            pdb_type=PDBType.CAPPED,
        )

    def run(self, system_dir, output_dir, config, args):
        skip_relax(system_dir, output_dir, config)
        logger.info("FastRelax skip complete.")


if __name__ == "__main__":
    SkipRelax().execute()
