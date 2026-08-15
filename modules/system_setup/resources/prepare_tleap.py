#!/usr/bin/env python3
import argparse
import logging
import os

from mdflow import utils
from mdflow.filenames import PDBType

logger = logging.getLogger(__name__)


def get_n_ions(solvated_complex_path, C=0.15):
    # parse CRYST1
    with open(solvated_complex_path) as f:
        for line in f:
            if line.startswith("CRYST1"):
                parts = line.split()
                a, b, c = map(float, parts[1:4])
                break
        else:
            raise SystemExit(
                "No CRYST1 line found in PDB. Use tleap/other to get box dims.",
            )

    V = a * b * c  # Å^3
    n_ions = round(0.000602214076 * C * V)
    return n_ions


def render_tleap_file(tleap_file, replacements):
    with open(tleap_file) as f:
        content = f.read()

    for placeholder, value in replacements.items():
        content = content.replace(placeholder, str(value))

    with open(tleap_file, "w") as f:
        f.write(content)


def stage_1(system_dir, output_dir, tleap_file, config):

    setup_cfg = config["system_setup"]
    forcefield = setup_cfg["forcefield"]
    water_forcefield = setup_cfg["water_forcefield"]
    solvent_box = setup_cfg["solvent_box"]
    padding = setup_cfg["solvation_padding"]

<<<<<<< HEAD
    pdb_in = utils.get_pdb_filepath(system_dir, PDBType.REDUCED)
=======
    pdb_in = utils.get_pdb_filepath(system_dir, PDBType.WITH_HYDROGENS)
>>>>>>> main
    pdb_out = utils.get_pdb_filepath(output_dir, PDBType.WITH_SOLVENT)

    render_tleap_file(
        tleap_file,
        {
            "FORCEFIELD": forcefield,
            "WATER_MODEL": water_forcefield,
            "PDB_IN": pdb_in,
            "SOLVENT_BOX": solvent_box,
            "PADDING": padding,
            "PDB_OUT": pdb_out,
        },
    )


def stage_2(system_dir, output_dir, tleap_file, config):

    setup_cfg = config["system_setup"]
    forcefield = setup_cfg["forcefield"]
    water_forcefield = setup_cfg["water_forcefield"]
    solvent_box = setup_cfg["solvent_box"]
    padding = setup_cfg["solvation_padding"]
    ionic_strength = setup_cfg["ionic_strength"]

<<<<<<< HEAD
    pdb_in = utils.get_pdb_filepath(system_dir, PDBType.REDUCED)
=======
    pdb_in = utils.get_pdb_filepath(system_dir, PDBType.WITH_HYDROGENS)
>>>>>>> main
    pdb_out = utils.get_pdb_filepath(output_dir, PDBType.WITH_SOLVENT)
    prmtop = utils.get_prmtop_filepath(output_dir)
    inpcrd = utils.get_inpcrd_filepath(output_dir)

    stage_1_solvated_pdb = utils.get_pdb_filepath(system_dir, PDBType.WITH_SOLVENT)
    n_ions = get_n_ions(stage_1_solvated_pdb, C=ionic_strength)

    render_tleap_file(
        tleap_file,
        {
            "FORCEFIELD": forcefield,
            "WATER_MODEL": water_forcefield,
            "PDB_IN": pdb_in,
            "SOLVENT_BOX": solvent_box,
            "PADDING": padding,
            "NUMBER_IONS": n_ions,
            "PRMTOP": prmtop,
            "INPCRD": inpcrd,
            "PDB_OUT": pdb_out,
        },
    )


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
        "--stage",
        type=int,
        required=True,
    )
    parser.add_argument(
        "--tleap_file",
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

    if args.stage == 1:
        if not utils.system_data_present(args.system_dir) or not utils.pdb_present(
            args.system_dir,
<<<<<<< HEAD
            pdb_type=PDBType.REDUCED,
=======
            pdb_type=PDBType.WITH_HYDROGENS,
>>>>>>> main
        ):
            logger.warning("Skipping, since missing required files!")
            return
        stage_1(args.system_dir, args.output_dir, args.tleap_file, config)
    elif args.stage == 2:
        if not utils.system_data_present(args.system_dir) or not utils.pdb_present(
            args.system_dir,
            pdb_type=PDBType.WITH_SOLVENT,
        ):
            logger.warning("Skipping, since missing required files!")
            return
        stage_2(args.system_dir, args.output_dir, args.tleap_file, config)

    logger.info("TLeap input preparation complete.")


if __name__ == "__main__":
    main()
