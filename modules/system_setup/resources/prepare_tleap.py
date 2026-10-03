#!/usr/bin/env python3
import argparse
import logging
import os

from mdflow import utils
from mdflow.filenames import LigandPDBType, PDBType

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


def build_ligand_replacements(
    system_dir,
    ligand_dir,
    ligand_cfg,
    logger,
    ligand_templates_dir=None,
):
    """
    Returns the LIGAND_SOURCE_BLOCK / LIGAND_LOAD_BLOCK / SYSTEM_ASSEMBLY_LINE
    substitutions for the tleap templates. When this row has no ligand,
    these collapse to the original no-ligand behavior: `system` is just the
    protein unit, loaded straight from PDB_IN, unchanged from before ligand
    support existed.

    Whether a ligand was *requested* is read from system_dir (the protein
    track), not ligand_dir: extract/protonate/parameterize_ligand.py only
    write ligand_dir's has_ligand=True on success, and log-and-continue
    (rather than raise) on failure, like every other step in this
    pipeline - so if we trusted ligand_dir alone, a failed ligand build
    would silently look identical to "no ligand requested" and the row
    would quietly get simulated without its ligand. Requiring the
    protein-track's ligand_resname (which survives failures - every
    protein-track step just copies system_data forward) to line up with
    real files in ligand_dir turns that into a loud failure instead.
    """
    no_ligand = {
        "LIGAND_SOURCE_BLOCK": "",
        "LIGAND_LOAD_BLOCK": "",
        "SYSTEM_ASSEMBLY_LINE": "system = protein",
    }

    system_data = utils.get_system_data(system_dir)
    resname = system_data.get("ligand_resname")
    if not resname:
        return no_ligand

    template = utils.get_ligand_template(ligand_templates_dir, resname, logger=logger)
    if template is not None:
        # A published AMBER template needs no antechamber/AM1-BCC run at
        # all - protonate_ligand.py/parameterize_ligand.py both no-op for
        # this resname (see their own template short-circuits), so the
        # only thing that made it into ligand_dir is the raw, untouched
        # extracted ligand PDB (copied forward for free by every stage's
        # copy_pdb_files boilerplate). tleap loads that PDB directly and
        # gets its charges/types from the template's own .prep/.frcmod.
        if ligand_dir is None:
            raise FileNotFoundError(
                f"ligand_resname={resname!r} has a static template but no "
                "ligand_dir was provided - extract_ligand.py failed "
                "upstream; check its logs.",
            )
        raw_pdb_path = utils.get_ligand_pdb_filepath(ligand_dir, LigandPDBType.RAW)
        if not os.path.isfile(raw_pdb_path):
            raise FileNotFoundError(
                f"ligand_resname={resname!r} has a static template but its "
                f"raw extracted PDB is missing from {ligand_dir!r} - "
                "extract_ligand.py failed upstream; check its logs.",
            )
        logger.info(
            f"Including ligand {resname!r} via its static AMBER template "
            f"({template['prep']}) in the tleap build",
        )
        loadparams = "\n".join(f"loadamberparams {f}" for f in template["frcmods"])
        # The community .prep file registers its unit under its own name
        # (often lowercase, e.g. "gtp"), not the PDB's residue name (e.g.
        # "GTP") - alias it so LIGAND_LOAD_BLOCK's `loadpdb` (which reads
        # residue names straight from the PDB) resolves correctly.
        alias = f"{resname} = {template['prep_unit_name']}"
        return {
            "LIGAND_SOURCE_BLOCK": (
                f"{loadparams}\nloadamberprep {template['prep']}\n{alias}"
            ),
            "LIGAND_LOAD_BLOCK": f"LIG = loadpdb {raw_pdb_path}",
            "SYSTEM_ASSEMBLY_LINE": "system = combine {protein LIG}",
        }

    if ligand_dir is None or not utils.ligand_params_present(ligand_dir):
        raise FileNotFoundError(
            f"ligand_resname={resname!r} was set for this system but the "
            f"ligand's .mol2/.frcmod are missing from {ligand_dir!r} - "
            "ligand parameterization failed upstream; check the "
            "extract_ligand/protonate_ligand/parameterize_ligand logs.",
        )

    mol2_path = utils.get_ligand_mol2_filepath(ligand_dir)
    frcmod_path = utils.get_ligand_frcmod_filepath(ligand_dir)

    net_charge = None
    if utils.system_data_present(ligand_dir):
        net_charge = utils.get_system_data(ligand_dir).get("ligand_net_charge")
    logger.info(
        f"Including ligand {resname!r} (net charge {net_charge}) in the tleap build",
    )

    return {
        "LIGAND_SOURCE_BLOCK": (
            f"source {ligand_cfg['forcefield']}\nloadamberparams {frcmod_path}"
        ),
        "LIGAND_LOAD_BLOCK": f"LIG = loadmol2 {mol2_path}",
        "SYSTEM_ASSEMBLY_LINE": "system = combine {protein LIG}",
    }


def stage_1(
    system_dir,
    output_dir,
    tleap_file,
    config,
    ligand_dir=None,
    ligand_templates_dir=None,
):

    setup_cfg = config["system_setup"]
    ligand_cfg = config["ligand_parameterization"]
    forcefield = setup_cfg["forcefield"]
    water_forcefield = setup_cfg["water_forcefield"]
    solvent_box = setup_cfg["solvent_box"]
    padding = setup_cfg["solvation_padding"]

    pdb_in = utils.get_pdb_filepath(system_dir, PDBType.REDUCED)
    pdb_out = utils.get_pdb_filepath(output_dir, PDBType.WITH_SOLVENT)

    replacements = {
        "FORCEFIELD": forcefield,
        "WATER_MODEL": water_forcefield,
        "PDB_IN": pdb_in,
        "SOLVENT_BOX": solvent_box,
        "PADDING": padding,
        "PDB_OUT": pdb_out,
    }
    replacements.update(
        build_ligand_replacements(
            system_dir,
            ligand_dir,
            ligand_cfg,
            logger,
            ligand_templates_dir=ligand_templates_dir,
        ),
    )

    render_tleap_file(tleap_file, replacements)


def stage_2(
    system_dir,
    output_dir,
    tleap_file,
    config,
    ligand_dir=None,
    ligand_templates_dir=None,
):

    setup_cfg = config["system_setup"]
    ligand_cfg = config["ligand_parameterization"]
    forcefield = setup_cfg["forcefield"]
    water_forcefield = setup_cfg["water_forcefield"]
    solvent_box = setup_cfg["solvent_box"]
    padding = setup_cfg["solvation_padding"]
    ionic_strength = setup_cfg["ionic_strength"]

    pdb_in = utils.get_pdb_filepath(system_dir, PDBType.REDUCED)
    pdb_out = utils.get_pdb_filepath(output_dir, PDBType.WITH_SOLVENT)
    prmtop = utils.get_prmtop_filepath(output_dir)
    inpcrd = utils.get_inpcrd_filepath(output_dir)

    stage_1_solvated_pdb = utils.get_pdb_filepath(system_dir, PDBType.WITH_SOLVENT)
    n_ions = get_n_ions(stage_1_solvated_pdb, C=ionic_strength)

    replacements = {
        "FORCEFIELD": forcefield,
        "WATER_MODEL": water_forcefield,
        "PDB_IN": pdb_in,
        "SOLVENT_BOX": solvent_box,
        "PADDING": padding,
        "NUMBER_IONS": n_ions,
        "PRMTOP": prmtop,
        "INPCRD": inpcrd,
        "PDB_OUT": pdb_out,
    }
    replacements.update(
        build_ligand_replacements(
            system_dir,
            ligand_dir,
            ligand_cfg,
            logger,
            ligand_templates_dir=ligand_templates_dir,
        ),
    )

    render_tleap_file(tleap_file, replacements)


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
        "--ligand_dir",
        help=(
            "Directory containing this row's ligand_parameterization "
            "output (ligand.mol2/ligand.frcmod + system_data.pkl). Omit "
            "for protein-only runs."
        ),
        default=None,
    )
    parser.add_argument(
        "--mdconfig",
        help="Path to the MD configuration YAML file.",
        required=True,
    )
    parser.add_argument(
        "--ligand_templates_dir",
        help=(
            "Directory of static published AMBER templates (see "
            "ligand_templates/manifest.json). A ligand_resname found "
            "there is loaded straight into tleap via loadamberprep, "
            "bypassing ligand_dir's .mol2/.frcmod entirely."
        ),
        default=None,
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
            pdb_type=PDBType.REDUCED,
        ):
            logger.warning("Skipping, since missing required files!")
            return
        stage_1(
            args.system_dir,
            args.output_dir,
            args.tleap_file,
            config,
            ligand_dir=args.ligand_dir,
            ligand_templates_dir=args.ligand_templates_dir,
        )
    elif args.stage == 2:
        if not utils.system_data_present(args.system_dir) or not utils.pdb_present(
            args.system_dir,
            pdb_type=PDBType.WITH_SOLVENT,
        ):
            logger.warning("Skipping, since missing required files!")
            return
        stage_2(
            args.system_dir,
            args.output_dir,
            args.tleap_file,
            config,
            ligand_dir=args.ligand_dir,
            ligand_templates_dir=args.ligand_templates_dir,
        )

    logger.info("TLeap input preparation complete.")


if __name__ == "__main__":
    main()
