#!/usr/bin/env python3
import logging
import os

import ligand_files
from mdflow import utils
from mdflow.filenames import LigandPDBType, PDBType
from mdflow.step import PipelineStep

logger = logging.getLogger(__name__)


def get_n_ions(solvated_complex_path, ionic_strength=0.15):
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
    return round(0.000602214076 * ionic_strength * V)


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
    output_dir,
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
        # copy_pdb_files boilerplate). tleap loads a hydrogen-free copy of
        # that PDB (see write_heavy_atom_pdb) and gets its charges/types -
        # and every hydrogen - from the template's own .prep/.frcmod.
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
        heavy_pdb_path = os.path.join(output_dir, "ligand_template_heavy.pdb")
        n_h, n_renamed = ligand_files.write_heavy_atom_pdb(
            raw_pdb_path, heavy_pdb_path, template["atom_renames"],
        )
        if n_h:
            logger.info(
                f"Dropped {n_h} deposited hydrogen(s) from {resname!r}; tleap "
                "rebuilds them from the template",
            )
        if template["atom_renames"]:
            if n_renamed == 0:
                raise ValueError(
                    f"{resname!r}: none of the atoms in "
                    f"{template['atom_renames']} were found in its extracted "
                    "PDB - check the ligand PDB's atom names.",
                )
            logger.info(
                f"Renamed {template['atom_renames']} in {resname!r} to fit "
                f"its {template['prep_unit_name']!r} template",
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
        # The alias alone keeps the template's own residue name ("gtp") in
        # the prmtop and every output PDB; rename the residue so the ligand
        # appears under the same name as the input PDB and ligand_resname
        # (e.g. GNP, which is simulated with the GTP template).
        alias += f'\nset {resname}.1 name "{resname}"'
        return {
            "LIGAND_SOURCE_BLOCK": (
                f"{loadparams}\nloadamberprep {template['prep']}\n{alias}"
            ),
            "LIGAND_LOAD_BLOCK": f"LIG = loadpdb {heavy_pdb_path}",
            "SYSTEM_ASSEMBLY_LINE": "system = combine {protein LIG}",
        }

    if ligand_dir is None or not ligand_files.ligand_params_present(ligand_dir):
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


def build_glycan_replacements(system_dir, setup_cfg, logger):
    """
    Returns the PDB_IN / GLYCAN_SOURCE_BLOCK / GLYCAN_BOND_BLOCK
    substitutions. Without glycans: the pdb4amber PDB and no extra lines,
    i.e. the original behaviour.

    With glycans (see prepare_glycans.py): load the GLYCAM-named PDB from
    prepareforleap instead, source the GLYCAM force field, and apply its
    bond lines. Those carry every non-peptide bond - glycan linkages AND
    disulfides - because prepareforleap's PDB has no CONECT records.

    has_glycans comes from the protein track and is set before
    prepare_glycans can fail, so a failed glycan step stops the build here
    instead of silently simulating the protein without its glycans.
    """
    system_data = utils.get_system_data(system_dir)
    if not system_data.get("has_glycans"):
        return {
            "PDB_IN": utils.get_pdb_filepath(system_dir, PDBType.PDB4AMBER),
            "GLYCAN_SOURCE_BLOCK": "",
            "GLYCAN_BOND_BLOCK": "",
        }

    bond_lines = system_data.get("glycan_bond_lines")
    glycam_pdb = utils.get_pdb_filepath(system_dir, PDBType.GLYCAM)
    if not bond_lines or not os.path.isfile(glycam_pdb):
        raise FileNotFoundError(
            "This system has glycans but prepare_glycans didn't produce its "
            f"bond lines / {PDBType.GLYCAM.filename()} - check the "
            "prepare_glycans log.",
        )

    logger.info(
        f"Including {len(system_data['glycan_residues'])} glycan residue(s) "
        f"via {glycam_pdb} ({len(bond_lines)} bond line(s))",
    )
    return {
        "PDB_IN": glycam_pdb,
        "GLYCAN_SOURCE_BLOCK": f"source {setup_cfg['glycan_forcefield']}",
        "GLYCAN_BOND_BLOCK": "\n".join(bond_lines),
    }


def build_phospho_replacements(pdb_in, setup_cfg, logger):
    """
    Returns the PHOSPHO_SOURCE_BLOCK substitution: the phosphorylated
    amino acid leaprc when PDB_IN has SEP/TPO/PTR (kept by fix_pdb instead
    of being substituted to SER/THR/TYR), nothing otherwise.
    """
    with open(pdb_in) as f:
        found = {
            line[17:20].strip()
            for line in f
            if line.startswith(("ATOM", "HETATM"))
            and line[17:20].strip() in utils.PHOSPHO_AA
        }
    if not found:
        return {"PHOSPHO_SOURCE_BLOCK": ""}

    logger.info(
        f"Phosphorylated residue(s) {sorted(found)} present; sourcing "
        f"{setup_cfg['phospho_forcefield']}",
    )
    return {"PHOSPHO_SOURCE_BLOCK": f"source {setup_cfg['phospho_forcefield']}"}


# Metal residue names (2+ and 3+ ions) that switch on the 12-6-4 ion model.
# Systems with none of these keep the default 12-6 ions.
METALS_1264 = {"MG", "CA", "ZN", "MN", "FE", "FE2", "CO", "NI", "CU", "CD", "HG", "SR", "BA"}


def has_1264_metal(pdb_path):
    """True if the PDB contains any residue named in METALS_1264."""
    with open(pdb_path) as f:
        return any(
            line[17:20].strip() in METALS_1264
            for line in f
            if line.startswith(("ATOM", "HETATM"))
        )


def ion_1264_block(pdb_in, setup_cfg):
    """
    tleap line that loads the 12-6-4 ion sizes (placed after the water model
    so it overrides the default 12-6 ones), or "" to keep the 12-6 ions.
    Used only when ion_1264 is on AND the system has a metal; the matching
    C4 terms are added after tleap by add_ion_1264.py.
    """
    if setup_cfg.get("ion_1264") and has_1264_metal(pdb_in):
        logger.info("Metal ion present: using 12-6-4 ion parameters")
        return "loadamberparams frcmod.ionslm_1264_opc"
    return ""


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

    pdb_out = utils.get_pdb_filepath(output_dir, PDBType.WITH_SOLVENT)

    replacements = {
        "FORCEFIELD": forcefield,
        "WATER_MODEL": water_forcefield,
        "SOLVENT_BOX": solvent_box,
        "PADDING": padding,
        "PDB_OUT": pdb_out,
    }
    replacements.update(build_glycan_replacements(system_dir, setup_cfg, logger))
    replacements["ION_PARAMS_BLOCK"] = ion_1264_block(replacements["PDB_IN"], setup_cfg)
    replacements.update(
        build_phospho_replacements(replacements["PDB_IN"], setup_cfg, logger),
    )
    replacements.update(
        build_ligand_replacements(
            system_dir,
            ligand_dir,
            output_dir,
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

    pdb_out = utils.get_pdb_filepath(output_dir, PDBType.WITH_SOLVENT)
    prmtop = utils.get_prmtop_filepath(output_dir)
    inpcrd = utils.get_inpcrd_filepath(output_dir)

    stage_1_solvated_pdb = utils.get_pdb_filepath(system_dir, PDBType.WITH_SOLVENT)
    n_ions = get_n_ions(stage_1_solvated_pdb, ionic_strength=ionic_strength)

    replacements = {
        "FORCEFIELD": forcefield,
        "WATER_MODEL": water_forcefield,
        "SOLVENT_BOX": solvent_box,
        "PADDING": padding,
        "NUMBER_IONS": n_ions,
        "PRMTOP": prmtop,
        "INPCRD": inpcrd,
        "PDB_OUT": pdb_out,
    }
    replacements.update(build_glycan_replacements(system_dir, setup_cfg, logger))
    replacements["ION_PARAMS_BLOCK"] = ion_1264_block(replacements["PDB_IN"], setup_cfg)
    replacements.update(
        build_phospho_replacements(replacements["PDB_IN"], setup_cfg, logger),
    )
    replacements.update(
        build_ligand_replacements(
            system_dir,
            ligand_dir,
            output_dir,
            ligand_cfg,
            logger,
            ligand_templates_dir=ligand_templates_dir,
        ),
    )

    render_tleap_file(tleap_file, replacements)


class PrepareTleap(PipelineStep):
    def add_arguments(self, parser):
        parser.add_argument("--stage", type=int, required=True)
        parser.add_argument("--tleap_file", required=True)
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
            "--ligand_templates_dir",
            help=(
                "Directory of static published AMBER templates (see "
                "ligand_templates/manifest.json). A ligand_resname found "
                "there is loaded straight into tleap via loadamberprep, "
                "bypassing ligand_dir's .mol2/.frcmod entirely."
            ),
            default=None,
        )

    def check_required_files(self, system_dir, args):
        required_pdb = PDBType.PDB4AMBER if args.stage == 1 else PDBType.WITH_SOLVENT
        return utils.system_data_present(system_dir) and utils.pdb_present(
            system_dir,
            pdb_type=required_pdb,
        )

    def run(self, system_dir, output_dir, config, args):
        kwargs = {
            "ligand_dir": args.ligand_dir,
            "ligand_templates_dir": args.ligand_templates_dir,
        }
        if args.stage == 1:
            stage_1(system_dir, output_dir, args.tleap_file, config, **kwargs)
        elif args.stage == 2:
            stage_2(system_dir, output_dir, args.tleap_file, config, **kwargs)
        logger.info("TLeap input preparation complete.")


if __name__ == "__main__":
    PrepareTleap().execute()
