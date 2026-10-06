import json
import logging
import os
import pickle
import shutil
import re

import numpy as np
import openmm
import pandas as pd
import parmed as pmd
import yaml
from mdflow.filenames import (
    INPCRD,
    LOG,
    PRMTOP,
    LIGAND_FRCMOD,
    LIGAND_MOL2,
    SYSTEM_DATA,
    TRAJECTORY_STATS,
    CheckpointType,
    LigandPDBType,
    PDBType,
    TrajectoryType,
    LigandPDBType,
)
from openmm import XmlSerializer
from openmm.app import ForceField, PDBFile, Simulation
from openmm.app.amberprmtopfile import AmberPrmtopFile

logger = logging.getLogger(__name__)

def load_md_config(config_path):
    """
    Load MD configuration from a YAML file.

    Args:
        config_path: Path to the md.yaml configuration file

    Returns:
        dict: Configuration dictionary with nested sections
    """
    with open(config_path) as f:
        return yaml.safe_load(f)


def serialize_simulation(topology, system, integrator, simulation):
    system_xml = XmlSerializer.serialize(system)
    integrator_xml = XmlSerializer.serialize(integrator)
    checkpoint_file = "checkpoint.chk"
    simulation.saveCheckpoint(checkpoint_file)
    with open(checkpoint_file, "rb") as f:
        checkpoint_data = f.read()
    return {
        "topology": topology,
        "system": system_xml,
        "integrator": integrator_xml,
        "checkpoint": checkpoint_data,
    }


def deserialize_simulation(serialized_data):
    topology = serialized_data["topology"]
    system = XmlSerializer.deserialize(serialized_data["system"])
    integrator = XmlSerializer.deserialize(serialized_data["integrator"])
    checkpoint_data = serialized_data["checkpoint"]
    simulation = Simulation(topology, system, integrator)
    checkpoint_file = "temp_checkpoint.chk"
    with open(checkpoint_file, "wb") as f:
        f.write(checkpoint_data)
    simulation.loadCheckpoint(checkpoint_file)
    return simulation


def get_forcefield(forcefield_files=None):
    if forcefield_files is None:
        forcefield_files = ["amber19/protein.ff19SB.xml", "amber19/tip3p.xml"]
    return ForceField(*forcefield_files)


def simulation_startup(
    prmtop_path,
    positions,
    temperature=298.15,
    friction=1.0,
    timestep=0.002,
    nonbonded_cutoff=1.0,
    box_vectors=None,
):
    """
    Initialize an OpenMM simulation with the given parameters.
    Returns:
        tuple: (simulation, system, integrator)
    """
    # AMBER stores box info in the inpcrd, not the prmtop - without passing
    # it through explicitly the topology ends up with no periodic box
    # vectors, and createSystem(nonbondedMethod=PME, ...) needs them to set
    # the system's default box.
    prmtop = AmberPrmtopFile(prmtop_path, periodicBoxVectors=box_vectors)

    topology = prmtop.topology

    system = prmtop.createSystem(
        nonbondedMethod=openmm.app.PME,
        nonbondedCutoff=nonbonded_cutoff * openmm.unit.nanometer,
        constraints=openmm.app.HBonds,
    )
    integrator = openmm.LangevinIntegrator(
        temperature * openmm.unit.kelvin,
        friction / openmm.unit.picosecond,
        timestep * openmm.unit.picoseconds,
    )

    # OpenMM's implicit "pick the fastest platform" selection gives no
    # visibility into why it might skip CUDA - request it explicitly and
    # log the real reason on failure instead of silently landing on CPU.
    try:
        platform = openmm.Platform.getPlatformByName("CUDA")
        simulation = Simulation(topology, system, integrator, platform)
    except Exception as e:
        logger.warning(f"CUDA platform unavailable ({e}); falling back to auto-selected platform")
        simulation = Simulation(topology, system, integrator)

    simulation.context.setPositions(positions)
    return simulation, system, integrator


def add_system_specific_logger(logger, system_dir):
    log_file_path = os.path.join(system_dir, LOG)
    file_handler = logging.FileHandler(log_file_path, mode="a")
    file_formatter = logging.Formatter("%(asctime)s - %(levelname)s - %(message)s")
    file_handler.setFormatter(file_formatter)
    logger.addHandler(file_handler)
    return file_handler


def copy_system_files(input_dir, output_dir):
    if not os.path.isdir(input_dir):
        raise FileNotFoundError(f"Input directory not found: {input_dir}")
    os.makedirs(output_dir, exist_ok=True)
    for entry in os.listdir(input_dir):
        src_path = os.path.join(input_dir, entry)
        dest_path = os.path.join(output_dir, entry)
        if os.path.isdir(src_path):
            continue 
        assert os.path.isfile(src_path)
        shutil.copy2(src_path, dest_path)


def log_coordinate_stats(positions, label, logger):
    coords = np.array(
        [[v.x, v.y, v.z] for v in positions.value_in_unit(openmm.unit.nanometer)],
    )
    centroid = coords.mean(axis=0)
    logger.info(f"[COORDS] {label}")
    logger.info(f"  centroid (nm): {centroid}")
    logger.info(f"  min (nm): {coords.min(axis=0)}")
    logger.info(f"  max (nm): {coords.max(axis=0)}")
    logger.info(f"  range (nm): {coords.max(axis=0) - coords.min(axis=0)}")


def log_coordinate_stats_prot(positions, topology, label, logger):
    coords = np.array(
        [[v.x, v.y, v.z] for v in positions.value_in_unit(openmm.unit.nanometer)],
    )
    protein_indices = [
        atom.index
        for atom in topology.atoms()
        if atom.residue.name not in ("HOH", "WAT", "NA", "CL")
        and atom.element is not None
    ]
    protein_coords = coords[protein_indices]
    centroid = protein_coords.mean(axis=0)
    box = topology.getPeriodicBoxVectors()
    logger.info(f"[COORDS] {label}")
    logger.info(f"  protein centroid (nm): {np.round(centroid, 3)}")
    logger.info(
        f"  protein coord range (nm): {np.round(protein_coords.min(axis=0), 3)} "
        f"to {np.round(protein_coords.max(axis=0), 3)}",
    )
    logger.info(f"  box vectors (nm): {box}")


def get_system_data(system_dir):
    with open(os.path.join(system_dir, SYSTEM_DATA), "rb") as f:
        return pickle.load(f)


def dump_system_data(system_dir, system_data):
    data_file = os.path.join(system_dir, SYSTEM_DATA)
    with open(data_file, "wb") as f:
        pickle.dump(system_data, f)


def system_data_present(system_dir):
    data_file = os.path.join(system_dir, SYSTEM_DATA)
    return os.path.isfile(data_file)


def log_file_present(system_dir):
    log_file = os.path.join(system_dir, LOG)
    return os.path.isfile(log_file)


def pdb_present(system_dir, pdb_type: PDBType):
    pdb_file = os.path.join(system_dir, pdb_type.filename())
    return os.path.isfile(pdb_file)


def checkpoint_present(system_dir, checkpoint_type: CheckpointType):
    chk_file = os.path.join(system_dir, checkpoint_type.filename())
    return os.path.isfile(chk_file)


def trajectory_present(system_dir, trajectory_type: TrajectoryType):
    traj_file = os.path.join(system_dir, trajectory_type.filename())
    return os.path.isfile(traj_file)


def trajectory_stats_present(system_dir):
    stats_file = os.path.join(system_dir, TRAJECTORY_STATS)
    return os.path.isfile(stats_file)


def inpcrd_present(system_dir):
    stats_file = os.path.join(system_dir, INPCRD)
    return os.path.isfile(stats_file)


def prmtop_present(system_dir):
    stats_file = os.path.join(system_dir, PRMTOP)
    return os.path.isfile(stats_file)


def load_trajectory_stats(system_dir):
    stats_file = os.path.join(system_dir, TRAJECTORY_STATS)
    return pd.read_csv(stats_file)


def get_pdb_filepath(system_dir, pdb_type: PDBType):
    return os.path.join(system_dir, pdb_type.filename())


def get_log_filepath(system_dir):
    return os.path.join(system_dir, LOG)


def get_prmtop_filepath(system_dir):
    return os.path.join(system_dir, PRMTOP)


def get_inpcrd_filepath(system_dir):
    return os.path.join(system_dir, INPCRD)


def get_ligand_pdb_filepath(system_dir, pdb_type: LigandPDBType):
    return os.path.join(system_dir, pdb_type.filename())


def get_ligand_mol2_filepath(system_dir):
    return os.path.join(system_dir, LIGAND_MOL2)


def get_ligand_frcmod_filepath(system_dir):
    return os.path.join(system_dir, LIGAND_FRCMOD)


def get_ligand_template(templates_dir, resname, logger=None):
    """
    Looks up resname in templates_dir's manifest.json (see
    modules/ligand_parameterization/resources/ligand_templates/) - a
    small, static, checked-in set of published AMBER residue templates
    (a .prep file plus whatever .frcmodation to
    cache here the way there is for antechamb file(s) it needs) for ligands
    someone has already parameterized, e.g. GTP from
    amber.manchester.ac.uk. There's no charge/atom-type derivation output (see
    ligand_param_cache.py): these files are the finished parameters,
    reused as-is on every run, not computed once and memoized.

    Returns None (a plain miss, not an error) if templates_dir is falsy,
    doesn't exist, or has no manifest entry for resname - callers fall
    back to the antechamber/AM1-BCC track for any ligand without a
    template on file. Otherwise returns
    {"prep": <abs path>, "prep_unit_name": <str>, "frcmods": [<abs path>, ...]}.
    prep_unit_name is the residue name the .prep file itself declares
    (often lowercase, e.g. "gtp" for a PDB residue named "GTP") - tleap
    registers the unit under exactly that name, so the caller needs it
    to alias the unit to the PDB's own (usually uppercase) residue name.

    A resname genuinely not covered by the manifest is a normal, silent
    miss (most ligands fall back to antechamber). But the other two miss
    reasons - no templates_dir passed in at all, or a templates_dir that
    doesn't actually contain a manifest.json - usually mean a wiring/
    staging problem (e.g. a Nextflow process missing the
    ligand_templates_dir input, or its directory not resolving inside a
    container) rather than "this ligand has no template", so those are
    worth a caller-visible log line to tell the two situations apart.
    """
    if not templates_dir:
        if logger is not None:
            logger.warning(
                "get_ligand_template: no templates_dir was provided - "
                "treating this as a cache miss and falling back to the "
                "antechamber/AM1-BCC track. If a template was expected "
                "here, check that this process's ligand_templates_dir "
                "input is actually wired up.",
            )
        return None
    manifest_path = os.path.join(templates_dir, "manifest.json")
    if not os.path.isfile(manifest_path):
        if logger is not None:
            logger.warning(
                f"get_ligand_template: no manifest.json found under "
                f"templates_dir={templates_dir!r} - treating this as a "
                "cache miss and falling back to the antechamber/AM1-BCC "
                "track. If a template was expected here, check that "
                "ligand_templates_dir staged/resolved correctly.",
            )
        return None
    with open(manifest_path) as f:
        manifest = json.load(f)
    entry = manifest.get(resname)
    if entry is None:
        if logger is not None:
            logger.info(
                f"get_ligand_template: no manifest entry for resname="
                f"{resname!r} in {manifest_path!r} - falling back to the "
                "antechamber/AM1-BCC track for this ligand.",
            )
        return None
    return {
        "prep": os.path.join(templates_dir, entry["prep"]),
        "prep_unit_name": entry["prep_unit_name"],
        "frcmods": [os.path.join(templates_dir, f) for f in entry["frcmods"]],
    }


def detect_templated_ligand_resname(pdb_path, templates_dir, logger=None):
    """
    Scans pdb_path's HETATM records for a resname covered by
    templates_dir's manifest.json (see get_ligand_template above), for
    CSV rows that leave ligand_resname blank. This only works for the
    static-template track: recognizing "this HETATM has a template" needs
    nothing but its resname, unlike the antechamber/AM1-BCC fallback
    track, which still needs an explicit ligand_resname (and
    ligand_smiles) since a protonation state/bond-order assignment can't
    be inferred from coordinates alone - see protonate_ligand.py.

    Returns None (not an error, just nothing to auto-detect) if
    templates_dir is falsy, has no manifest, or no HETATM resname in the
    file (after excluding water/standard amino acids/tleap's own known
    monatomic ions - none of those need this pipeline's ligand handling)
    matches a manifest entry. Raises ValueError if more than one distinct
    HETATM resname matches - this pipeline parameterizes a single ligand
    per row, so an ambiguous auto-detection needs the CSV's
    ligand_resname to disambiguate explicitly rather than silently
    guessing which one was meant.
    """
    if not templates_dir:
        return None
    manifest_path = os.path.join(templates_dir, "manifest.json")
    if not os.path.isfile(manifest_path):
        return None
    with open(manifest_path) as f:
        manifest = json.load(f)
    if not manifest:
        return None

    excluded = STANDARD_AA | WATER_RESNAMES | KNOWN_IONS
    found = set()
    with open(pdb_path) as f:
        for line in f:
            if not line.startswith("HETATM") or len(line) < 20:
                continue
            resname = line[17:20].strip()
            if resname in excluded:
                continue
            if resname in manifest:
                found.add(resname)

    if not found:
        return None
    if len(found) > 1:
        raise ValueError(
            f"Multiple HETATM residues with a static AMBER template were "
            f"found in {pdb_path!r} ({sorted(found)}) - set ligand_resname "
            "explicitly in the CSV to disambiguate; auto-detection only "
            "applies when exactly one templated ligand is present.",
        )
    (resname,) = found
    if logger is not None:
        logger.info(
            f"Auto-detected ligand_resname={resname!r} from a static AMBER "
            "template match (no ligand_resname was set in the CSV for "
            "this row).",
        )
    return resname


def ligand_params_present(system_dir):
    return os.path.isfile(get_ligand_mol2_filepath(system_dir)) and os.path.isfile(
        get_ligand_frcmod_filepath(system_dir),
    )


def get_checkpoint_filepath(system_dir, checkpoint_type: CheckpointType):
    return os.path.join(system_dir, checkpoint_type.filename())


def get_trajectory_filepath(system_dir, trajectory_type: TrajectoryType):
    return os.path.join(system_dir, trajectory_type.filename())


def get_trajectory_stats_filepath(system_dir):
    return os.path.join(system_dir, TRAJECTORY_STATS)


def write_to_pdb_file(
    system_dir,
    pdb_type: PDBType,
    topology,
    positions,
    add_chain_info=False,
    system_dir_with_chain_info=None,
    pdb_with_chain_info_type: PDBType | None = None,
    prmtop_path=None,
):
    if add_chain_info:
        assert system_dir_with_chain_info is not None
        assert pdb_with_chain_info_type is not None
        assert prmtop_path is not None

    path = os.path.join(system_dir, pdb_type.filename())
    with open(path, "w") as f:
        PDBFile.writeFile(topology, positions, f, keepIds=True)

    if add_chain_info:
        pdb_with_chain_info_path = os.path.join(
            system_dir_with_chain_info, pdb_with_chain_info_type.filename(),
        )
        add_chain_info_to_pdb(
            prmtop_path=prmtop_path,
            target_pdb_path=path,
            pdb_with_chain_info_path=pdb_with_chain_info_path,
        )


def add_chain_info_to_pdb(prmtop_path, target_pdb_path, pdb_with_chain_info_path):
    parm_sys = pmd.load_file(prmtop_path, xyz=target_pdb_path)
    action = pmd.tools.addPDB(parm_sys, pdb_with_chain_info_path)
    action.execute()
    parm_sys.save(target_pdb_path, overwrite=True)


def get_from_pdbfile(system_dir, pdb_type: PDBType) -> PDBFile:
    path = os.path.join(system_dir, pdb_type.filename())
    return PDBFile(path)


def copy_pdb_files(origin_dir, target_dir):
    if not os.path.isdir(origin_dir):
        raise FileNotFoundError(f"Origin directory not found: {origin_dir}")
    os.makedirs(target_dir, exist_ok=True)
    for entry in os.listdir(origin_dir):
        if not entry.endswith(".pdb"):
            continue
        src_path = os.path.join(origin_dir, entry)
        if not os.path.isfile(src_path):
            continue
        shutil.copy2(src_path, os.path.join(target_dir, entry))


def move_log_file(origin_dir, target_dir):
    if not os.path.isdir(origin_dir):
        raise FileNotFoundError(f"Origin directory not found: {origin_dir}")
    os.makedirs(target_dir, exist_ok=True)
    if log_file_present(origin_dir):
        with (
            open(get_log_filepath(origin_dir)) as file_in,
            open(get_log_filepath(target_dir), "w") as file_out,
        ):
            content = file_in.read()
            file_out.write(content)

def copy_prmtop_file(origin_dir, target_dir):
    if not os.path.isdir(origin_dir):
        raise FileNotFoundError(f"Origin directory not found: {origin_dir}")
    os.makedirs(target_dir, exist_ok=True)
    if prmtop_present(origin_dir):
        shutil.copy2(get_prmtop_filepath(origin_dir), get_prmtop_filepath(target_dir))


def parse_chain_field(value, field_name):
    """
    Normalize ligand_chains / receptor_chains from CSV into a Python list of strings.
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
    return [s]

STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "ASH", "CYS", "CYM", "CYX", "GLN", "GLU",
    "GLH", "GLY", "HIS", "HID", "HIE", "HIP", "ILE", "LEU", "LYS", "LYN",
    "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}

WATER_RESNAMES = {"HOH", "WAT"}

# PDB-deposition resnames (bare element symbol, or the PDB's own 2-4 char
# ion code) for the monatomic ions AmberTools' atomic_ions.lib recognizes
# directly by name - i.e. tleap loads these with no warning, same as the
# Na+/Cl- this pipeline adds itself for neutralization. Anything NOT in
# this set (or STANDARD_AA/WATER_RESNAMES/the declared ligand) has no
# tleap template at all and gets stripped as an unwanted heterogen (see
# strip_unwanted_hetatms) rather than crashing tleap's final parameter
# check with "does not have a type".
KNOWN_IONS = {
    "AG", "AL", "BA", "BR", "BE", "CA", "CD", "CE", "CL", "CO", "CR", "CS",
    "CU", "CU1", "DY", "ER", "EU", "F", "FE", "FE2", "GD", "GD3", "HG",
    "IN", "IOD", "K", "LA", "LI", "LU", "MG", "MN", "NA", "NH4", "NI",
    "ND", "PB", "PD", "PR", "PT", "RB", "RA", "SM", "SR", "SN", "TB",
    "TL", "TH", "TM", "Y", "YB", "YB2", "ZN", "ZR",
}


def strip_unwanted_hetatms(pdb_path, keep_resnames, output_dir, logger=None):
    """
    Writes a copy of pdb_path with every HETATM residue removed whose
    resname isn't in keep_resnames, and returns the copy's path. ATOM
    lines are left untouched.

    Real depositions routinely carry crystallization additives (a
    disulfide, glycerol, PEG, sulfate, DMSO...) that have no residue
    template in ff19SB/GAFF2/tleap's ion library and aren't the ligand
    this run declared via ligand_resname. Left in, tleap builds a
    placeholder unit for them and only fails much later, at the final
    parameter check ("Atom ... does not have a type") - by then it's
    unclear which HETATM caused it. Stripping them here, with each
    removal logged by name, means a real crystallization artifact is
    dropped loudly instead of silently reaching tleap.
    """
    stripped_path = os.path.join(output_dir, "_unwanted_hetatm_stripped.pdb")
    removed = {}
    with open(pdb_path) as f_in, open(stripped_path, "w") as f_out:
        for line in f_in:
            if line.startswith("HETATM") and len(line) >= 20:
                resname = line[17:20].strip()
                if resname not in keep_resnames:
                    removed[resname] = removed.get(resname, 0) + 1
                    continue
            f_out.write(line)

    if removed and logger is not None:
        for resname, count in sorted(removed.items()):
            logger.warning(
                f"  Stripped unrecognized heterogen {resname!r} ({count} "
                "atom(s)) - not a standard residue, water, known ion, or "
                "the declared ligand; treated as a crystallization "
                "artifact with no tleap template.",
            )

    return stripped_path


def chains_needing_caps(fixer):
    '''
    Compares each chain's actual first/last present residue directly
    against SEQRES's first/last entry. A mismatch means something is
    missing at that end (whether an artifact, a disordered stretch, or
    anything else) - since terminal gaps are never filled back in (see
    fix_pdb.py), that end is flagged for capping instead. A match means
    nothing is missing there: it's a genuine terminus.

    Deliberately doesn't go through fixer.missingResidues/chainOffset -
    PDBFixer's own SEQRES alignment can fail to populate missingResidues
    for a chain at all (see unalignable_seqres_chains), which would make
    "no entry for this chain" indistinguishable from "checked, nothing
    missing". Comparing the raw first/last residue names directly doesn't
    depend on that alignment succeeding.

    Only polymer chains are considered (skips chains with no standard
    amino acid, e.g. a solvent block sharing a polymer's chain letter -
    see unalignable_seqres_chains for why that matters).

    Returns (cap_n, cap_c), each a list of (chain_id, residue) tuples for
    the chain's actual first/last present residue.
    '''
    cap_n, cap_c = [], []

    for chain in fixer.topology.chains():
        residues= list(chain.residues())
        if not residues:
            continue
        if not any(r.name.upper() in STANDARD_AA for r in residues):
            continue
        sequence= next(
            (s for s in fixer.sequences if s.chainId == chain.id), None,
        )
        if sequence is None or not sequence.residues:
            continue
        first= residues[0]
        if first.name.upper() != sequence.residues[0].upper():
            cap_n.append((chain.id, first))
        last= residues[-1]
        if last.name.upper() != sequence.residues[-1].upper():
            cap_c.append((chain.id, last))

    return cap_n, cap_c


def chain_seqres_span(chain):
    """
    Replicates the residue-number span PDBFixer's findMissingResidues()
    computes internally (its "chainWithGaps" array) before trying to align
    SEQRES against it: max(id) - min(id) + 1 over the chain's residues,
    with insertion codes "unfolded" the same way PDBFixer's own algorithm
    does - each insertion-coded residue shifts every residue from that
    point on up by one, since PDBFixer's OpenMM-parsed residue.id is just
    the bare number (insertion code stored separately), so two residues
    like "184" and "184A" would otherwise collide on the same id.
    """
    residues = list(chain.residues())
    ids = [int(r.id) for r in residues]
    for i, res in enumerate(residues):
        if res.insertionCode not in ("", " "):
            for j in range(i, len(residues)):
                ids[j] += 1
    return max(ids) - min(ids) + 1

def strip_hetatm_residue(pdb_path, resname, output_dir):
    """
    Writes a copy of pdb_path with every ATOM/HETATM line for `resname`
    removed, and returns the copy's path. PDBFixer, PROPKA and pdb4amber
    are all built around the 20 standard amino-acid templates and have no
    idea what to do with a small-molecule ligand - the ligand has to be
    kept out of that track entirely and parameterized separately (see the
    ligand_parameterization module), which reads it from the untouched
    PDBType.ORIGINAL file instead.
    """
    stripped_path = os.path.join(output_dir, "_ligand_stripped_input.pdb")
    with open(pdb_path) as f_in, open(stripped_path, "w") as f_out:
        for line in f_in:
            if (
                line.startswith(("ATOM", "HETATM"))
                and len(line) >= 20
                and line[17:20].strip() == resname
            ):
                continue
            f_out.write(line)
    return stripped_path


def extract_hetatm_residue(pdb_path, resname, out_path, logger=None):
    """
    Writes the HETATM records for the first (chain_id, resSeq) instance of
    `resname` found in pdb_path out to out_path as a minimal standalone
    PDB. Returns the number of distinct residue instances of `resname`
    found in the source file, so callers can warn when a ligand code
    appears more than once (e.g. two bound copies) - only the first
    instance is extracted; multi-copy ligands aren't supported yet.
    """
    resname = resname.strip()
    instances = []
    kept_lines = []
    kept_key = None
    with open(pdb_path) as f:
        for line in f:
            if not line.startswith("HETATM") or len(line) < 26:
                continue
            if line[17:20].strip() != resname:
                continue
            key = (line[21], line[22:26])
            if key not in instances:
                instances.append(key)
            if kept_key is None:
                kept_key = key
            if key == kept_key:
                kept_lines.append(line)

    if len(instances) > 1 and logger is not None:
        logger.warning(
            f"  Ligand resname {resname!r} appears at {len(instances)} "
            f"distinct positions {instances}; using only the first "
            f"{kept_key} - multi-copy ligands aren't supported yet.",
        )

    with open(out_path, "w") as f:
        f.writelines(kept_lines)
        f.write("END\n")

    return len(instances)


def renumber_chains_sequential(pdb_path, output_path, logger=None,  bond_distance_cutoff=2.0):
    """
    Rewrites resSeq/iCode for standard-amino-acid residues so a PDB-
    numbering gap that's actually a pure numbering artifact (the peptide
    bond is intact) becomes consecutive, while a gap that's a genuine
    missing/disordered stretch (no real bond there) keeps its original
    numbering. Writes the result to output_path.

 Blindly closing every numbering gap would be its own bug: a real
    missing loop almost always has a numbering gap too (that's usually
    *why* the deposited numbering has a gap there), and forcing that
    numbering to be consecutive would fool parmed into drawing a
    fictitious peptide bond across a gap that was never physically there
    - a silent, unphysical topology instead of the loud crash this whole
    fix started from. So each gap is checked geometrically before being
    closed: the previous residue's C and this residue's N, read straight
    from the input file's coordinates (before pdb4amber/reduce touch
    anything), have to be within bond_distance_cutoff angstroms - the
    same 2.0 A threshold pdb4amber's own (distance-based, but otherwise
    unrelated) find_gaps() diagnostic uses - for the gap to be treated as
    a numbering artifact and folded away. A pair that fails that check
    (too far apart, or missing a backbone C/N atom to even measure) keeps
    its original numbering, so pdb4amber's own gap detection still sees
    the discontinuity and inserts a TER there, same as it correctly
    should for a real break.

    Only STANDARD_AA residues are touched (mirrors chains_needing_caps/
    unalignable_seqres_chains: a water/ion/hetero residue has no
    head/tail template, so it was never subject to parmed's check and its
    own numbering, gapped or not, is left alone). Each chain's new
    numbering starts at that chain's own first residue's original number,
    so a chain with no artifact gaps is untouched byte-for-byte.

    Note: a genuine break that's correctly left alone here still isn't
    capped (no ACE/NME) by this function - that's a separate, pre-
    existing gap in fix_pdb.py's capping logic (it only looks at each
    chain's overall first/last residue vs SEQRES, never an internal
    break), so a real internal gap will still hit the same tleap "does
    not have a type" failure this whole fix targets, just for the
    legitimate reason this time instead of a numbering artifact.

    Returns the full old->new correspondence for every standard-amino-
    acid residue considered (changed or not - an unaffected residue maps
    to itself, so a downstream consumer doing a lookup never has to
    special-case "missing from the map" as "unchanged"), as a list of
    {"chain", "old_resnum", "old_icode", "new_resnum"} dicts. The caller
    is expected to persist this (e.g. into system_data) if it needs to
    survive past this step. The same mapping is also written as a CSV to
    f"{output_path}.renumber_map.csv" purely for human inspection
    alongside the renumbered PDB.
    """
    with open(pdb_path) as f:
        lines = f.readlines()

    # Pass 1: one entry per residue, in file order, carrying its backbone
    # C and N coordinates (when present) - needed to tell a real break
    # apart from a numbering artifact before any renumbering decision.
    residues = []
    residue_index = {}  # (chain, old_resnum, old_icode) -> index into residues
    for line in lines:
        if not line.startswith(("ATOM", "HETATM")) or len(line) < 27:
            continue
        if line[17:20].strip() not in STANDARD_AA:
            continue
        chain_id = line[21]
        old_resnum = line[22:26]
        old_icode = line[26]
        key = (chain_id, old_resnum, old_icode)
        if key not in residue_index:
            residue_index[key] = len(residues)
            residues.append(
                {
                    "chain": chain_id,
                    "old_resnum": old_resnum,
                    "old_icode": old_icode,
                    "C": None,
                    "N": None,
                },
            )
        atom_name = line[12:16].strip()
        if atom_name in ("C", "N") and len(line) >= 54:
            try:
                pos = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError:
                pos = None
            if pos is not None:
                residues[residue_index[key]][atom_name] = pos

    # Pass 2: decide each residue's new number, chain by chain. Folding
    # (new = previous_new + 1) happens only when the previous residue's C
    # is within bond_distance_cutoff of this residue's N; otherwise this
    # residue keeps its own original number, deliberately reproducing a
    # numbering discontinuity at a real break.
    prev_by_chain = {}
    breaks = []
    for res in residues:
        chain_id = res["chain"]
        prev = prev_by_chain.get(chain_id)
        if prev is None:
            res["new_resnum"] = int(res["old_resnum"])
        else:
            bonded = (
                prev["C"] is not None
                and res["N"] is not None
                and _distance(prev["C"], res["N"]) <= bond_distance_cutoff
            )
            if bonded:
                res["new_resnum"] = prev["new_resnum"] + 1
            else:
                res["new_resnum"] = int(res["old_resnum"])
                if res["new_resnum"] != prev["new_resnum"] + 1:
                    breaks.append((chain_id, prev, res))
        prev_by_chain[chain_id] = res

    residue_map = {
        (res["chain"], res["old_resnum"], res["old_icode"]): res["new_resnum"]
        for res in residues
    }

    out_lines = []
    for line in lines:
        if (
            line.startswith(("ATOM", "HETATM"))
            and len(line) >= 27
            and line[17:20].strip() in STANDARD_AA
        ):
            new_num = residue_map[(line[21], line[22:26], line[26])]
            line = line[:22] + f"{new_num:>4d}" + " " + line[27:]
        out_lines.append(line)

    with open(output_path, "w") as f:
        f.writelines(out_lines)

    map_path = output_path + ".renumber_map.csv"
    with open(map_path, "w") as f:
        f.write("chain,old_resnum,old_icode,new_resnum\n")
        for res in residues:
            f.write(
                f"{res['chain']},{res['old_resnum'].strip()},"
                f"{res['old_icode'].strip()},{res['new_resnum']}\n",
            )

    changed = [
        res
        for res in residues
        if int(res["old_resnum"]) != res["new_resnum"] or res["old_icode"].strip()
    ]

    if logger is not None:
        if changed:
            by_chain = {}
            for res in changed:
                by_chain.setdefault(res["chain"], []).append(res)
            for chain_id, entries in sorted(by_chain.items()):
                first = entries[0]
                logger.warning(
                    f"  Chain {chain_id}: renumbered {len(entries)} residue(s) "
                    "to close PDB-numbering gap(s)/insertion code(s) confirmed "
                    "to have an intact peptide bond (C-N <= "
                    f"{bond_distance_cutoff} A) - pdb4amber's bond assignment "
                    "requires strictly consecutive residue numbers regardless "
                    "of 3D distance, so a numbering convention with built-in "
                    "gaps (e.g. chymotrypsin's chymotrypsinogen-based "
                    "numbering) or insertion codes gets spuriously split into "
                    "extra TER-delimited fragments otherwise. First affected "
                    f"residue: {first['old_resnum'].strip()}"
                    f"{first['old_icode'].strip()} -> {first['new_resnum']}. "
                    f"Full old->new mapping written to "
                    f"{os.path.basename(map_path)}.",
                )
        else:
            logger.info(
                "  No residue renumbering needed; all chains already sequential.",
            )
        for chain_id, prev, res in breaks:
            logger.info(
                f"  Chain {chain_id}: kept the numbering gap at "
                f"{prev['old_resnum'].strip()} -> "
                f"{res['old_resnum'].strip()}{res['old_icode'].strip()} as-is "
                "- the C-N distance there exceeds the bond cutoff (or a "
                "backbone atom is missing), so this looks like a genuine "
                "missing/disordered stretch rather than a numbering "
                "artifact; pdb4amber will still see this gap and insert a "
                "TER there.",
            )

    return [
        {
            "chain": res["chain"],
            "old_resnum": res["old_resnum"].strip(),
            "old_icode": res["old_icode"].strip(),
            "new_resnum": res["new_resnum"],
        }
        for res in residues
    ]


def _distance(a, b):
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5


def strip_hetatm_residue(pdb_path, resname, output_dir):
    """
    Writes a copy of pdb_path with every ATOM/HETATM line for `resname`
    removed, and returns the copy's path. PDBFixer, PROPKA and pdb4amber
    are all built around the 20 standard amino-acid templates and have no
    idea what to do with a small-molecule ligand - the ligand has to be
    kept out of that track entirely and parameterized separately (see the
    ligand_parameterization module), which reads it from the untouched
    PDBType.ORIGINAL file instead.
    """
    stripped_path = os.path.join(output_dir, "_ligand_stripped_input.pdb")
    with open(pdb_path) as f_in, open(stripped_path, "w") as f_out:
        for line in f_in:
            if (
                line.startswith(("ATOM", "HETATM"))
                and len(line) >= 20
                and line[17:20].strip() == resname
            ):
                continue
            f_out.write(line)
    return stripped_path


def extract_hetatm_residue(pdb_path, resname, out_path, logger=None):
    """
    Writes the HETATM records for the first (chain_id, resSeq) instance of
    `resname` found in pdb_path out to out_path as a minimal standalone
    PDB. Returns the number of distinct residue instances of `resname`
    found in the source file, so callers can warn when a ligand code
    appears more than once (e.g. two bound copies) - only the first
    instance is extracted; multi-copy ligands aren't supported yet.
    """
    resname = resname.strip()
    instances = []
    kept_lines = []
    kept_key = None
    with open(pdb_path) as f:
        for line in f:
            if not line.startswith("HETATM") or len(line) < 26:
                continue
            if line[17:20].strip() != resname:
                continue
            key = (line[21], line[22:26])
            if key not in instances:
                instances.append(key)
            if kept_key is None:
                kept_key = key
            if key == kept_key:
                kept_lines.append(line)

    if len(instances) > 1 and logger is not None:
        logger.warning(
            f"  Ligand resname {resname!r} appears at {len(instances)} "
            f"distinct positions {instances}; using only the first "
            f"{kept_key} - multi-copy ligands aren't supported yet.",
        )

    with open(out_path, "w") as f:
        f.writelines(kept_lines)
        f.write("END\n")

    return len(instances)


def unalignable_seqres_chains(fixer):
    """
    Flags chains where PDBFixer's findMissingResidues() cannot possibly
    align SEQRES to the structure, because the chain's PDB-numbering span
    (see chain_seqres_span) is longer than SEQRES itself - the length
    PDBFixer slides SEQRES across would be negative, so its alignment loop
    body never executes and the chain is silently dropped from
    self.missingResidues entirely, indistinguishable from a chain that was
    checked and genuinely has nothing missing. This only catches the
    length-mismatch failure mode (e.g. a numbering convention with
    built-in gaps, like trypsin's chymotrypsinogen-based numbering, or
    enough insertion codes to widen the span past SEQRES); a chain whose
    span fits but whose content doesn't actually match SEQRES at any
    offset would fail alignment too and isn't caught by this check.

    Returns a list of (chain_id, span, seqres_length) for flagged chains.
    """
    flagged = []
    for chain in fixer.topology.chains():
        residues = list(chain.residues())
        if not residues:
            continue
        
        if not any(r.name.upper() in STANDARD_AA for r in residues):
            continue
        sequence = next(
            (s for s in fixer.sequences if s.chainId == chain.id), None,
        )
        if sequence is None:
            continue
        span = chain_seqres_span(chain)
        if span > len(sequence.residues):
            flagged.append((chain.id, span, len(sequence.residues)))
    return flagged


def internal_chain_breaks(fixer, gap_distance_cutoff=2.0):
    """
    Finds internal chain breaks that PDBFixer's own missing-residue
    detection can't be trusted to have resolved - either because a
    chain's numbering makes SEQRES alignment impossible in the first
    place (see unalignable_seqres_chains), or because a gap PDBFixer did
    find was deliberately left unfilled for being too long to model
    reliably (see fix_pdb.py's max_fillable_gap). Either way, tleap
    otherwise tries to bond straight across the gap using each flanking
    residue's ordinary mid-chain atoms - geometrically nonsensical, since
    the two residues can be arbitrarily far apart - unless both sides get
    capped (NME before the gap, ACE after) the same way a genuine chain
    terminus already is. This is a different problem from the
    pdb4amber/parmed numbering-driven bonding quirk
    renumber_chains_sequential() works around downstream: that one fires
    on a numbering artifact where the peptide bond is actually intact;
    this one is for tleap building directly off this topology, before
    pdb4amber ever sees it, across a gap that's really not bonded.

    Must be called after fixer.addMissingAtoms(): a short gap PDBFixer
    decided to fill in is real, bonded residues by then and correctly
    won't be flagged; only a gap still physically absent at that point
    (too long to fill, or in a chain PDBFixer never even attempted) shows
    up as a break. Calling this before addMissingAtoms() would flag every
    not-yet-filled gap, fillable ones included.

    Within each chain (only chains with a standard amino acid are
    considered, same filter as chains_needing_caps), walks residues() in
    file order and measures the C-N distance between each consecutive
    pair (ignoring any non-standard residue riding along in the same
    chain object, e.g. a trailing water/ion block - same reasoning as
    chains_needing_caps). A pair further apart than gap_distance_cutoff
    angstroms, or missing either backbone atom, is a real break.

    Returns a list of (chain_id, prev_residue, next_residue) tuples, one
    per internal break found - the caller (fix_pdb.py) turns each into
    two capping instructions.
    """
    breaks = []
    for chain in fixer.topology.chains():
        residues = [r for r in chain.residues() if r.name.upper() in STANDARD_AA]
        prev_res = None
        prev_c = None
        for res in residues:
            c_pos = n_pos = None
            for atom in res.atoms():
                pos = fixer.positions[atom.index].value_in_unit(openmm.unit.angstrom)
                if atom.name == "C":
                    c_pos = tuple(pos)
                elif atom.name == "N":
                    n_pos = tuple(pos)
            if prev_res is not None:
                bonded = (
                    prev_c is not None
                    and n_pos is not None
                    and _distance(prev_c, n_pos) <= gap_distance_cutoff
                )
                if not bonded:
                    breaks.append((chain.id, prev_res, res))
            prev_res, prev_c = res, c_pos
    return breaks


_LYS_ZETA_H = re.compile(r"^\d?HZ\d?$")
_CYS_THIOL_H = re.compile(r"^\d?HG\d?$")
_HIS_NAMES = {"HIS", "HID", "HIE", "HIP"}

# Residue names a residue may legitimately change between when PROPKA sees
# it and pdb4amber --reduce writes it (protonation/tautomer/disulfide
# renames). Anything else changing name means the two files are out of
# step and the order-based mapping below can't be trusted.
_RESNAME_EQUIVALENTS = {
    "HIS": _HIS_NAMES,
    "CYS": {"CYS", "CYX", "CYM"},
    "LYS": {"LYS", "LYN"},
    "ASP": {"ASP", "ASH"},
    "GLU": {"GLU", "GLH"},
    "HOH": {"HOH", "WAT"},
}


def _residue_sequence(pdb_path):
    """[(chain_id, res_num, icode, resname), ...] in file order."""
    residues = []
    last = None
    with open(pdb_path) as f:
        for line in f:
            if not line.startswith(("ATOM", "HETATM")) or len(line) < 27:
                continue
            key = (line[21], line[22:26], line[26])
            if key != last:
                residues.append(
                    (line[21], int(line[22:26]), line[26].strip(), line[17:20].strip()),
                )
                last = key
    return residues


def map_residues_by_order(ref_pdb_path, target_pdb_path):
    """
    Returns {(chain, res_num) in ref: (chain, res_num) in target}, pairing
    residues by their position in the file.

    Needed because PROPKA's (chain, res_num) keys come from the pre-
    pdb4amber numbering, but pdb4amber renumbers every residue 1..N across
    all chains (e.g. 1BRS: PROPKA's barnase A39 is A38 in 05_reduced.pdb,
    barstar D2 is D111) - looking a PROPKA key up directly in the reduced
    file silently hits the wrong residue. Neither renumbering step
    reorders residues, so file order is the stable identity.

    Raises ValueError if the residue counts differ or a residue's name
    changes beyond the protonation renames in _RESNAME_EQUIVALENTS. Keys
    shared by insertion-coded residues are left out (ambiguous), so a
    lookup on one fails loudly downstream instead of guessing.
    """
    ref = _residue_sequence(ref_pdb_path)
    target = _residue_sequence(target_pdb_path)
    if len(ref) != len(target):
        raise ValueError(
            f"Can't map residues {ref_pdb_path!r} -> {target_pdb_path!r}: "
            f"{len(ref)} vs {len(target)} residues.",
        )

    mapping = {}
    ambiguous = set()
    for (rc, rn, ri, rname), (tc, tn, _, tname) in zip(ref, target):
        if tname not in _RESNAME_EQUIVALENTS.get(rname, {rname}):
            raise ValueError(
                f"Can't map residues {ref_pdb_path!r} -> {target_pdb_path!r}: "
                f"{rname} {rc}{rn}{ri} lines up with {tname} {tc}{tn} - "
                "the files are out of step.",
            )
        key = (rc, rn)
        if key in mapping or ri:
            ambiguous.add(key)
        mapping[key] = (tc, tn)
    for key in ambiguous:
        mapping.pop(key, None)
    return mapping


def fix_titratable_hydrogens(pdb_path, propka_variants, residue_map=None, logger=None):
    """
    Deletes the one hydrogen atom that distinguishes a PROPKA-flagged
    LYS->LYN or CYS->CYM protonation state from pdb4amber --reduce's
    default (full) protonation, then renames that residue to the variant.
    Rewrites pdb_path in place.

    This runs *after* --reduce, unlike the ASH/GLH renaming in
    protonation.py's apply_propka_renaming() (which runs before it, on
    the heavy-atom-only structure). The two directions aren't symmetric:
    ASH/GLH each *add* one hydrogen relative to the default ASP/GLU
    --reduce already builds correctly, and tleap cleanly auto-fills a
    genuinely-missing atom from its own template - the same mechanism
    that works for any other missing atom, so renaming before --reduce
    is fine there. LYN/CYM each *remove* one hydrogen relative to the
    default LYS/CYS --reduce builds, and reduce's own AMBER-name
    recognition (its bundled residue connectivity database - not the
    pdb4amber Python package's own RESPROT/AMBER_SUPPORTED_RESNAMES
    tables, which list ASH/GLH but use "LYH" instead of "LYN" and have
    no CYM entry at all) doesn't reliably hydrogenate a pre-renamed
    LYN/CYM residue: it can add zero (or oddly-named) zeta/thiol
    hydrogens, leaving amino19.lib's LYN/CYM templates unable to find
    the atom they expect by name - which is why tleap ends up
    auto-building one itself and failing "does not have a type" on it.
    Letting --reduce fully protonate as plain LYS/CYS first (which it's
    reliable at) and then deterministically removing the specific extra
    hydrogen ourselves sidesteps needing --reduce to understand these
    variant names at all.

    HIP is the other post-reduce case, for a different reason: reduce
    must still see plain HIS so it picks the ring flip (and, for neutral
    His, the HID/HIE tautomer) from the H-bond network. It scores geometry
    only, so it can't know PROPKA wants the ring charged; renaming its
    HID/HIE/HIS to HIP afterwards is enough - no atom is deleted, and tleap
    builds whichever of HD1/HE2 is missing from the HIP template, on the
    ring orientation reduce chose.

    propka_variants is the full {(chain, res_num): variant} dict from
    protonation.py's assign_protonation_states() - only entries whose
    variant is "LYN", "CYM" or "HIP" are acted on here; ASH/GLH entries
    (already handled upstream) are ignored. Its keys use the numbering
    PROPKA saw, not pdb4amber's; residue_map (from map_residues_by_order)
    translates them to pdb_path's numbering. Without it, keys are looked
    up as-is - only correct if nothing renumbered in between.

    Raises ValueError if a flagged residue isn't found, isn't the residue
    type the variant implies, or doesn't carry the expected number of
    removable hydrogens (3 for LYS->LYN, 1 for CYS->CYM, matched by name
    against reduce's usual "HZ1"/"1HZ"-style naming) - silently changing
    the wrong residue (or atom) would produce a chemically wrong system,
    so this fails loud instead of guessing.
    """
    targets = {}
    for key, variant in propka_variants.items():
        if variant not in ("LYN", "CYM", "HIP"):
            continue
        if residue_map is not None:
            if key not in residue_map:
                raise ValueError(
                    f"PROPKA flagged chain {key[0]!r} residue {key[1]} for "
                    f"{variant}, but it has no unambiguous counterpart in "
                    f"{pdb_path!r} (missing, or an insertion-coded residue).",
                )
            key = residue_map[key]
        targets[key] = variant
    if not targets:
        return

    with open(pdb_path) as f:
        lines = f.readlines()

    residue_lines = {}
    for i, line in enumerate(lines):
        if not line.startswith(("ATOM", "HETATM")) or len(line) < 27:
            continue
        chain_id = line[21]
        try:
            res_num = int(line[22:26].strip())
        except ValueError:
            continue
        key = (chain_id, res_num)
        if key in targets:
            residue_lines.setdefault(key, []).append(i)

    drop_indices = set()
    for key, variant in targets.items():
        indices = residue_lines.get(key)
        if not indices:
            raise ValueError(
                f"PROPKA flagged chain {key[0]!r} residue {key[1]} for "
                f"{variant}, but no matching residue was found in "
                f"{pdb_path!r} after pdb4amber --reduce - check "
                "chain/residue numbering stayed consistent through "
                "renumber_chains_sequential.",
            )
        new_resname = f"{variant:<3s}"[:3]
        if variant == "HIP":
            current = {lines[i][17:20].strip() for i in indices}
            if not current <= _HIS_NAMES:
                raise ValueError(
                    f"PROPKA flagged chain {key[0]!r} residue {key[1]} for "
                    f"HIP, but that residue in {pdb_path!r} is {current} - "
                    "the PROPKA -> reduced-file residue mapping is off.",
                )
            for i in indices:
                lines[i] = lines[i][:17] + new_resname + lines[i][20:]
            continue
        pattern = _LYS_ZETA_H if variant == "LYN" else _CYS_THIOL_H
        expected = 3 if variant == "LYN" else 1
        h_indices = [i for i in indices if pattern.match(lines[i][12:16].strip())]
        if len(h_indices) != expected:
            names = [lines[i][12:16].strip() for i in indices]
            raise ValueError(
                f"PROPKA flagged chain {key[0]!r} residue {key[1]} for "
                f"{variant}, expected {expected} removable hydrogen(s) "
                f"on it after pdb4amber --reduce but found "
                f"{len(h_indices)} matching atom(s) - reduce's actual "
                f"hydrogen naming for this residue didn't match what "
                f"was expected. Residue atoms: {names}",
            )
        drop = h_indices[-1]
        drop_indices.add(drop)
        for i in indices:
            if i == drop:
                continue
            lines[i] = lines[i][:17] + new_resname + lines[i][20:]

    out_lines = [line for i, line in enumerate(lines) if i not in drop_indices]

    with open(pdb_path, "w") as f:
        f.writelines(out_lines)

    if logger is not None:
        for key, variant in sorted(targets.items()):
            if variant == "HIP":
                logger.info(
                    f"  Chain {key[0]} residue {key[1]}: renamed to HIP "
                    "(PROPKA pKa > pH); tleap adds the missing ring H.",
                )
                continue
            logger.info(
                f"  Chain {key[0]} residue {key[1]}: removed the extra "
                f"hydrogen pdb4amber --reduce added by default and "
                f"renamed to {variant} (PROPKA-assigned protonation "
                "state).",
            )