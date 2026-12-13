#!/usr/bin/env python3
import logging
import os
from collections import Counter

import ligand_files
from ensembleflow import utils
from ensembleflow.filenames import LigandPDBType, PDBType
from ensembleflow.step import PipelineStep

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
        # Static template: tleap loads the raw ligand without hydrogens and
        # takes charges, types and hydrogens from the .prep/.frcmod.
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
            raw_pdb_path,
            heavy_pdb_path,
            template["atom_renames"],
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
        # The .prep unit name (e.g. "gtp") differs from the PDB resname;
        # alias it for loadpdb and keep the PDB resname in the output.
        alias = f"{resname} = {template['prep_unit_name']}"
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


def build_structure_replacements(system_dir, setup_cfg, logger):
    """
    PDB_IN / GLYCAN_SOURCE_BLOCK / LEAP_BOND_BLOCK substitutions. PDB_IN is
    clean's prepareforleap PDB (glycans already merged in), and
    LEAP_BOND_BLOCK its bond lines: the disulfides and glycan linkages,
    which reach tleap only this way since that PDB has no CONECT records.
    (Not named BOND_BLOCK: render_tleap_file replaces substrings, and that
    would also hit ZAFF_BOND_BLOCK.)
    """
    system_data = utils.get_system_data(system_dir)
    if "leap_bond_lines" not in system_data:
        raise KeyError(
            "system_data has no leap_bond_lines - clean's prepare_for_leap "
            "step didn't run or failed; without them tleap would drop the "
            "disulfides silently.",
        )
    bond_lines = system_data["leap_bond_lines"]
    pdb_in = utils.get_pdb_filepath(system_dir, PDBType.PREPARED)

    glycan_source_block = ""
    if system_data.get("has_glycans"):
        glycan_source_block = f"source {setup_cfg['glycan_forcefield']}"
        logger.info(
            f"Including {len(system_data['glycan_residues'])} glycan residue(s); "
            f"sourcing {setup_cfg['glycan_forcefield']}",
        )
    logger.info(f"tleap reads {pdb_in} with {len(bond_lines)} bond line(s)")

    return {
        "PDB_IN": pdb_in,
        "GLYCAN_SOURCE_BLOCK": glycan_source_block,
        "LEAP_BOND_BLOCK": "\n".join(bond_lines),
    }


def build_phospho_replacements(pdb_in, setup_cfg, logger):
    """Sources the phospho-amino-acid leaprc if PDB_IN has SEP/TPO/PTR."""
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


# Metals (2+/3+) that switch on 12-6-4 ions.
METALS_1264 = {
    "MG",
    "CA",
    "ZN",
    "MN",
    "FE",
    "FE2",
    "CO",
    "NI",
    "CU",
    "CD",
    "HG",
    "SR",
    "BA",
}


def has_1264_metal(pdb_path):
    with open(pdb_path) as f:
        return any(
            line[17:20].strip() in METALS_1264
            for line in f
            if line.startswith(("ATOM", "HETATM"))
        )


ZAFF_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "zaff")

# ZAFF centers (Peters et al., JCTC 2010).
# (n Cys, bound His atoms) -> (center ID, Zn, Cys, His resnames, atom types)
ZAFF_CENTERS = {
    (4, ()): (1, "ZN1", "CY1", None, ("S1",)),
    (3, ("ND1",)): (2, "ZN2", "CY2", "HE1", ("S2", "N1")),
    (3, ("NE2",)): (3, "ZN3", "CY3", "HD1", ("S3", "N2")),
    (2, ("NE2", "NE2")): (4, "ZN4", "CY4", "HD2", ("S4", "N3")),
    (1, ("NE2", "NE2", "NE2")): (5, "ZN5", "CY5", "HD3", ("S5", "N4")),
}
ZAFF_ZN_RESNAMES = {center[1] for center in ZAFF_CENTERS.values()}


def plan_zaff_sites(pdb_lines, logger):
    """
    Matches each Zn to a ZAFF center. Returns one dict per matched Zn with
    its center, residue renames keyed by PDB (chain, resnum), and tleap
    bond lines (which use tleap's residue numbering). Unmatched Zn stay
    nonbonded, with a warning.
    """
    sites = utils.find_zinc_sites(pdb_lines)
    residue_use = Counter(lig["index"] for site in sites for lig in site["ligands"])

    plans = []
    for site in sites:
        chain, resnum = site["key"]
        label = f"ZN {chain}{resnum}"
        ligands = site["ligands"]
        desc = (
            ", ".join(
                f"{lig['resname']} {lig['key'][0]}{lig['key'][1]} {lig['atom']}"
                for lig in ligands
            )
            or "none"
        )

        n_cys = sum(lig["parent"] == "CYS" for lig in ligands)
        his_atoms = tuple(
            sorted(lig["atom"] for lig in ligands if lig["parent"] == "HIS"),
        )
        center = ZAFF_CENTERS.get((n_cys, his_atoms)) if len(ligands) == 4 else None

        if len({lig["index"] for lig in ligands}) != len(ligands):
            problem = "a His binds it with both ring N"
        elif any(residue_use[lig["index"]] > 1 for lig in ligands):
            problem = "a ligand also binds another Zn"
        elif center is None:
            problem = f"its {len(ligands)} Cys/His ligand(s) match no ZAFF center"
        else:
            problem = None
        if problem:
            logger.warning(
                f"{label}: {problem} ({desc}); keeping the nonbonded Zn2+ model",
            )
            continue

        center_id, zn_name, cys_name, his_name, _types = center
        renames = {site["key"]: zn_name}
        bond_lines = []
        for lig in ligands:
            renames[lig["key"]] = cys_name if lig["parent"] == "CYS" else his_name
            bond_lines.append(
                f"bond protein.{site['index'] + 1}.ZN "
                f"protein.{lig['index'] + 1}.{lig['atom']}",
            )
        logger.info(f"{label}: ZAFF center {center_id} ({desc})")
        plans.append(
            {
                "label": label,
                "center": center,
                "renames": renames,
                "bond_lines": bond_lines,
            },
        )
    return plans


def write_zaff_pdb(pdb_lines, plans, out_path):
    """
    Copies pdb_lines with the ZAFF residues renamed and a TER around each
    ZAFF Zn (its template has chain-link atoms). Only renames and inserts
    TERs, so the residue order (and the LEAP_BOND_BLOCK numbering) is unchanged.
    """
    renames = {}
    for plan in plans:
        renames.update(plan["renames"])
    zn_keys = {key for key, name in renames.items() if name in ZAFF_ZN_RESNAMES}

    out = []
    for line in pdb_lines:
        if line.startswith("TER") and out and out[-1].startswith("TER"):
            continue
        if not line.startswith(("ATOM", "HETATM")):
            out.append(line)
            continue
        key = (line[21], int(line[22:26]))
        if key in renames:
            line = line[:17] + f"{renames[key]:>3}" + line[20:]
        if key in zn_keys:
            if out and not out[-1].startswith("TER"):
                out.append("TER\n")
            out.append(line)
            out.append("TER\n")
            continue
        out.append(line)

    with open(out_path, "w") as f:
        f.writelines(out)


def build_zaff_replacements(pdb_in, output_dir, setup_cfg, logger):
    """
    PDB_IN / ZAFF_SOURCE_BLOCK / ZAFF_BOND_BLOCK substitutions. With
    zinc_model "zaff", matched Zn sites are renamed, parameterized and
    bonded; otherwise PDB_IN is unchanged and the blocks are empty.

    ZAFF is loaded before ff19SB so ff19SB keeps its own O2/N2/N3/NT
    types, which ZAFF.frcmod redefines.
    """
    unchanged = {"PDB_IN": pdb_in, "ZAFF_SOURCE_BLOCK": "", "ZAFF_BOND_BLOCK": ""}
    zinc_model = setup_cfg.get("zinc_model", "nonbonded")
    if zinc_model not in ("zaff", "nonbonded"):
        raise ValueError(
            "system_setup.zinc_model must be 'zaff' or 'nonbonded', "
            f"got {zinc_model!r}",
        )
    if zinc_model == "nonbonded":
        return unchanged

    with open(pdb_in) as f:
        pdb_lines = f.readlines()
    plans = plan_zaff_sites(pdb_lines, logger)
    if not plans:
        return unchanged

    zaff_pdb = utils.get_pdb_filepath(output_dir, PDBType.ZAFF)
    write_zaff_pdb(pdb_lines, plans, zaff_pdb)

    atom_types = sorted({"ZN"}.union(*(plan["center"][4] for plan in plans)))
    type_specs = " ".join(
        f'{{ "{t}" "{"Zn" if t == "ZN" else t[0]}" "sp3" }}' for t in atom_types
    )
    source_block = "\n".join(
        [
            f"addAtomTypes {{ {type_specs} }}",
            f"loadamberprep {os.path.join(ZAFF_DIR, 'ZAFF.prep')}",
            f"loadamberparams {os.path.join(ZAFF_DIR, 'ZAFF.frcmod')}",
        ],
    )
    bond_block = "\n".join(line for plan in plans for line in plan["bond_lines"])

    logger.info(
        f"ZAFF: {len(plans)} bonded Zn site(s); tleap reads {zaff_pdb}",
    )
    return {
        "PDB_IN": zaff_pdb,
        "ZAFF_SOURCE_BLOCK": source_block,
        "ZAFF_BOND_BLOCK": bond_block,
    }


def ion_1264_block(pdb_in, setup_cfg):
    """12-6-4 ion parameters if enabled and a metal is present.

    C4 terms are added by add_ion_1264.py.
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
    replacements.update(build_structure_replacements(system_dir, setup_cfg, logger))
    # ZAFF renames PDB_IN; ion_1264_block must see the renamed Zn.
    replacements.update(
        build_zaff_replacements(replacements["PDB_IN"], output_dir, setup_cfg, logger),
    )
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
    replacements.update(build_structure_replacements(system_dir, setup_cfg, logger))
    # ZAFF renames PDB_IN; ion_1264_block must see the renamed Zn.
    replacements.update(
        build_zaff_replacements(replacements["PDB_IN"], output_dir, setup_cfg, logger),
    )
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
        required_pdb = PDBType.PREPARED if args.stage == 1 else PDBType.WITH_SOLVENT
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
