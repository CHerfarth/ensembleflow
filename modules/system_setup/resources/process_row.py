#!/usr/bin/env python3
import argparse
import csv
import logging
import os
import shutil
import sys
import traceback

from mdflow import utils
from mdflow.filenames import PDBType

logger = logging.getLogger(__name__)


def process_pdb_row(row, output_dir, config, ligand_templates_dir=None):
    """
    Processes a single row from the CSV.
    """
    name = row["name"]
    pdb_path = row["pdb_path"]

    os.makedirs(output_dir, exist_ok=True)

    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        logger.info(f"========== Starting Processing: {name} ==========")
        logger.info(f"Input PDB: {pdb_path}")
        logger.info(f"Output Directory: {output_dir}")

        # Copy the raw PDB through untouched - an OpenMM/PDBFixer round-trip
        # here would drop SEQRES before fix_pdb.py's PDBFixer ever gets to
        # use it for missing-residue detection.
        original_pdb_path = utils.get_pdb_filepath(output_dir, PDBType.ORIGINAL)
        shutil.copy2(pdb_path, original_pdb_path)

        system_data = {}
        for key in row:
            system_data[key] = row[key]
        if "ligand_chains" in system_data:
            system_data["ligand_chains"] = utils.parse_chain_field(
                system_data["ligand_chains"],
                "ligand_chains",
            )
        if "receptor_chains" in system_data:
            system_data["receptor_chains"] = utils.parse_chain_field(
                system_data["receptor_chains"],
                "receptor_chains",
            )
        # Small-molecule ligand (e.g. a bound drug/cofactor), as opposed to
        # ligand_chains above which names a protein binder chain. Both are
        # optional and independent of each other.
        if "ligand_resname" in system_data:
            system_data["ligand_resname"] = (
                system_data["ligand_resname"] or ""
            ).strip() or None
        if "ligand_smiles" in system_data:
            system_data["ligand_smiles"] = (
                system_data["ligand_smiles"] or ""
            ).strip() or None

        # A row with no ligand_resname might still carry a co-crystallized
        # ligand that already has a static AMBER template (see
        # ligand_templates/manifest.json) - detecting that needs nothing
        # from the CSV beyond the resname itself, so it's worth trying
        # before treating the row as protein-only. Done here, at the one
        # point both the protein track and LIGAND_PARAMETERIZATION branch
        # off from, so whichever resname is used is consistent across
        # both (LIGAND_PARAMETERIZATION alone setting it wouldn't reach
        # prepare_tleap.py's read of the protein track's system_data).
        if not system_data.get("ligand_resname"):
            detected = utils.detect_templated_ligand_resname(
                original_pdb_path,
                ligand_templates_dir,
                logger=logger,
            )
            if detected:
                system_data["ligand_resname"] = detected

        utils.dump_system_data(system_dir=output_dir, system_data=system_data)

    except Exception as e:
        logger.error(f"Failed processing {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)
        return output_dir


def main():
    parser = argparse.ArgumentParser(
        description="Process a CSV file to mutate and merge chains in PDB files.",
    )
    parser.add_argument("--csv_file", help="Path to the input CSV file.", required=True)
    parser.add_argument(
        "--output_dir",
        help="Directory to save preprocessed PDBs and their data",
        required=True,
    )
    parser.add_argument(
        "--mdconfig",
        help="Path to the MD configuration YAML file.",
        required=True,
    )
    parser.add_argument(
        "--name_output",
        help=(
            "Name of the env var for the last system in the csv. The name is "
            "written to '<name_env>' so the calling shell can export it."
        ),
        default="SYSTEM_NAME",
    )
    parser.add_argument(
        "--ligand_templates_dir",
        help=(
            "Directory of static published AMBER templates (see "
            "ligand_templates/manifest.json), used to auto-detect "
            "ligand_resname for a row that leaves it blank. Omit to "
            "disable auto-detection (ligand_resname must then be set "
            "explicitly in the CSV for any row with a ligand)."
        ),
        default=None,
    )
    args = parser.parse_args()

    config = utils.load_md_config(args.mdconfig)

    if not os.path.exists(args.csv_file):
        logger.error("Input CSV file not found: %s", args.csv_file)

    os.makedirs(args.output_dir, exist_ok=True)

    with open(args.csv_file, encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row in reader:
            process_pdb_row(
                row,
                args.output_dir,
                config,
                ligand_templates_dir=args.ligand_templates_dir,
            )
            system_data = utils.get_system_data(system_dir=args.output_dir)
            with open(f"{args.name_output}", "w") as name_file:
                name_file.write(system_data["name"])

    logger.info("All rows processed.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
