#!/usr/bin/env python3
import argparse
import csv
import json
import logging
import os
import shutil
import traceback

import ligand_detection
from mdflow import utils
from mdflow.filenames import PDBType

logger = logging.getLogger(__name__)


def parse_chain_field(value, field_name):
    """
    Normalize ligand_chains / receptor_chains from CSV into a Python list of strings.

    Accepts a JSON list ('["B", "C"]'), a comma-separated string ("B,C"),
    or a single chain ID ("B").
    """
    if value is None:
        return []
    if isinstance(value, list):
        return [str(x).strip() for x in value if str(x).strip()]
    if not isinstance(value, str):
        return [str(value).strip()] if str(value).strip() else []
    s = value.strip()
    if not s:
        return []
    if s.startswith("[") and s.endswith("]"):
        try:
            parsed = json.loads(s)
        except json.JSONDecodeError as e:
            raise ValueError(
                f"Failed to parse {field_name} as JSON list: {value}",
            ) from e
        if isinstance(parsed, list):
            return [str(x).strip() for x in parsed if str(x).strip()]
        return [str(parsed).strip()] if str(parsed).strip() else []
    return [c.strip() for c in s.split(",") if c.strip()]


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

        original_pdb_path = utils.get_pdb_filepath(output_dir, PDBType.ORIGINAL)
        shutil.copy2(pdb_path, original_pdb_path)

        system_data = {}
        for key in row:
            system_data[key] = row[key]
        if "ligand_chains" in system_data:
            system_data["ligand_chains"] = parse_chain_field(
                system_data["ligand_chains"],
                "ligand_chains",
            )
        if "receptor_chains" in system_data:
            system_data["receptor_chains"] = parse_chain_field(
                system_data["receptor_chains"],
                "receptor_chains",
            )

        if "ligand_resname" in system_data:
            system_data["ligand_resname"] = (
                system_data["ligand_resname"] or ""
            ).strip() or None
        if "ligand_smiles" in system_data:
            system_data["ligand_smiles"] = (
                system_data["ligand_smiles"] or ""
            ).strip() or None
        if not system_data.get("ligand_resname"):
            detected = ligand_detection.detect_templated_ligand_resname(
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
    utils.setup_console_logging()
    main()
