#!/usr/bin/env python3
import logging
import os
from collections import Counter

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


ZAFF_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "zaff")

# Which Cys/His bind each Zn: utils.find_zinc_sites (the same cutoffs
# protonate.py used to make them CYM/HIE/HID). Each ligand has "parent"
# (CYS/HIS) and "atom" (SG/ND1/NE2) for the ZAFF_CENTERS lookup below, and
# "index" + 1 is its tleap residue number for the `bond` lines.

# The 4-coordinate Cys/His centers of ZAFF (Peters et al., JCTC 2010).
# Key: (number of Cys, sorted His atoms bound to the Zn).
# Value: (center ID, Zn resname, Cys resname, His resname, new atom types).
# The bound His atom fixes the tautomer: ND1-bound = HIE, NE2-bound = HID.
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
    Matches every Zn in the PDB to a ZAFF center and works out what tleap
    needs for it. Returns one dict per Zn that gets ZAFF:
        {"label": "ZN A388",
         "center": the ZAFF_CENTERS value,
         "renames": {(chain, resnum): new resname},   # the Zn and its 4 ligands
         "bond_lines": ["bond protein.388.ZN protein.81.SG", ...]}

    renames uses the PDB's own (chain, resnum), read straight from each
    line by write_zaff_pdb. The bond lines use tleap's residue numbers
    instead (utils.find_zinc_sites "index" + 1: tleap counts residues
    1.. in file order) and the unit name "protein" from the tleap
    templates.

    A Zn stays on the nonbonded model, with a warning, when a His binds it
    with both ring N, a ligand also binds another Zn (e.g. Zn clusters - a
    residue can't take two ZAFF names), or its ligands aren't 4 Cys/His in
    a combination ZAFF_CENTERS has (e.g. a water or Asp ligand).
    """
    sites = utils.find_zinc_sites(pdb_lines)
    # How many Zn each ligand atom/residue is bound to, over all sites.
    residue_use = Counter(lig["index"] for site in sites for lig in site["ligands"])

    plans = []
    for site in sites:
        chain, resnum = site["key"]
        label = f"ZN {chain}{resnum}"
        ligands = site["ligands"]
        desc = ", ".join(
            f"{lig['resname']} {lig['key'][0]}{lig['key'][1]} {lig['atom']}"
            for lig in ligands
        ) or "none"

        n_cys = sum(lig["parent"] == "CYS" for lig in ligands)
        his_atoms = tuple(sorted(lig["atom"] for lig in ligands if lig["parent"] == "HIS"))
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
            {"label": label, "center": center, "renames": renames, "bond_lines": bond_lines},
        )
    return plans


def write_zaff_pdb(pdb_lines, plans, out_path):
    """
    Writes pdb_lines to out_path with each ZAFF site's residues renamed
    (plan["renames"], from plan_zaff_sites) and a TER on both sides of each
    ZAFF Zn.

    Only the residue name (columns 18-20) of the renamed residues changes;
    every other line, CONECT records included, is copied unchanged.
    CONECT records are how disulfides reach tleap, which is why this edits
    the text instead of re-writing the file with parmed/OpenMM (both drop
    them).

    The TERs matter because a ZAFF Zn template has chain-link atoms like an
    amino acid: without a TER, tleap would bond the Zn into the chain next
    to it.
    """
    renames = {}
    for plan in plans:
        renames.update(plan["renames"])
    zn_keys = {key for key, name in renames.items() if name in ZAFF_ZN_RESNAMES}

    out = []
    for line in pdb_lines:
        if line.startswith("TER") and out and out[-1].startswith("TER"):
            continue  # a TER was already added after a ZAFF Zn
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
    Returns the PDB_IN / ZAFF_SOURCE_BLOCK / ZAFF_BOND_BLOCK substitutions
    for the tleap templates.

    With zinc_model "zaff", every Zn that plan_zaff_sites matches to a ZAFF
    center is built as a bonded site: PDB_IN becomes a copy of the input
    PDB with the site renamed (write_zaff_pdb), the source block loads the
    ZAFF atom types and parameter files, and the bond block bonds each Zn
    to its 4 ligand atoms. The renamed Zn (ZN1-ZN5) is not in
    METALS_1264, so ion_1264_block - which reads the new PDB_IN - doesn't
    switch on 12-6-4 ions for it.

    With zinc_model "nonbonded" (the default, the behaviour before ZAFF), or
    when no Zn matches a ZAFF center, PDB_IN is unchanged and both blocks
    are empty.

    The templates put the source block BEFORE the force field, on purpose.
    ZAFF.frcmod also defines O2, N2, N3 and NT, which are standard ff19SB
    types (O2 = Asp/Glu carboxylate O, N2 = Arg N, N3 = Lys NZ / N-term).
    tleap uses the last-loaded definition of a type, so loading ZAFF after
    ff19SB gave every Asp/Glu oxygen ZAFF's LJ (1.77/0.152 instead of
    1.6612/0.21). Loaded first, ff19SB wins those types. ZAFF's own types
    (ZN, S1-S5, N1, N4) and all its Zn bonded terms aren't in ff19SB, so
    they survive. The only ZAFF_CENTERS types it overrides are N2/N3
    (centers 3 and 4), whose LJ is 1.82/0.17 in ZAFF vs 1.824/0.17 in
    ff19SB. A center added later whose Zn-bound atom is typed O2 or NT
    would silently get the ff19SB values, so check this before adding one.
    """
    unchanged = {"PDB_IN": pdb_in, "ZAFF_SOURCE_BLOCK": "", "ZAFF_BOND_BLOCK": ""}
    zinc_model = setup_cfg.get("zinc_model", "nonbonded")
    if zinc_model not in ("zaff", "nonbonded"):
        raise ValueError(
            f"system_setup.zinc_model must be 'zaff' or 'nonbonded', got {zinc_model!r}",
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

    # addAtomTypes tells tleap each new type's element and hybridization:
    # ZN is zinc, S1-S5 are sulfur and N1-N4 nitrogen (ZAFF_CENTERS).
    atom_types = sorted({"ZN"}.union(*(plan["center"][4] for plan in plans)))
    type_specs = " ".join(
        f'{{ "{t}" "{"Zn" if t == "ZN" else t[0]}" "sp3" }}' for t in atom_types
    )
    source_block = "\n".join([
        f"addAtomTypes {{ {type_specs} }}",
        f"loadamberprep {os.path.join(ZAFF_DIR, 'ZAFF.prep')}",
        f"loadamberparams {os.path.join(ZAFF_DIR, 'ZAFF.frcmod')}",
    ])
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
    # After the glycans (it renames whichever PDB tleap will load) and
    # before ion_1264_block (which must see the renamed ZAFF Zn).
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
    replacements.update(build_glycan_replacements(system_dir, setup_cfg, logger))
    # After the glycans (it renames whichever PDB tleap will load) and
    # before ion_1264_block (which must see the renamed ZAFF Zn).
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
