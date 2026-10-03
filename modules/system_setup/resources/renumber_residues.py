#!/usr/bin/env python3
import argparse
import logging
import os
import sys
import traceback

from mdflow import utils
from mdflow.filenames import PDBType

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

        mapping = utils.renumber_chains_sequential(pdb_path, out_path, logger=logger)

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
        pdb_type=PDBType.PROPKA,
    ):
        logger.warning("Skipping, since missing required files!")
        return

    renumber(args.system_dir, args.output_dir, config)

    logger.info("Residue renumbering complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
