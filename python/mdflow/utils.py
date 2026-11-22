from __future__ import annotations

import json
import logging
import os
import pickle
import shutil
import sys

import numpy as np
import openmm
import pandas as pd
import parmed as pmd
import yaml
from mdflow.filenames import (
    GLYCANS_RAW,
    INPCRD,
    LIGAND_FRCMOD,
    LIGAND_MOL2,
    LOG,
    PRMTOP,
    SYSTEM_DATA,
    TRAJECTORY_STATS,
    CheckpointType,
    LigandPDBType,
    PDBType,
    TrajectoryType,
)
from openmm.app import PDBFile, Simulation
from openmm.app.amberprmtopfile import AmberPrmtopFile

logger = logging.getLogger(__name__)


def setup_console_logging() -> None:
    """Configure the root logger to print INFO+ messages to stdout."""
    root = logging.getLogger()
    root.setLevel(logging.INFO)
    handler = logging.StreamHandler(sys.stdout)
    handler.setFormatter(logging.Formatter("%(levelname)s: %(message)s"))
    root.addHandler(handler)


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

    properties = {"DeterministicForces": "true", "Precision": "mixed"}

    try:
        platform = openmm.Platform.getPlatformByName("CUDA")
        simulation = Simulation(topology, system, integrator, platform, properties)
    except Exception as e:
        logger.warning(
            f"CUDA platform unavailable ({e}); falling back to auto-selected platform",
        )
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


def get_ligand_sdf_filepath(system_dir):
    # Bond-order companion to the PROTONATED ligand PDB, written by
    # protonate_ligand.py - see ligand_param_cache.py for why the SDF
    # (not the PDB) is the connectivity source on a parameterization
    # cache hit.
    return os.path.join(system_dir, LigandPDBType.PROTONATED.value + ".sdf")


def get_ligand_mol2_filepath(system_dir):
    return os.path.join(system_dir, LIGAND_MOL2)


def get_ligand_frcmod_filepath(system_dir):
    return os.path.join(system_dir, LIGAND_FRCMOD)


def get_glycans_raw_filepath(system_dir):
    return os.path.join(system_dir, GLYCANS_RAW)


SUGAR_MAP_FILENAME = "Carbohydrate_PDB_Glycam_Names.txt"


def find_sugar_map():
    """
    Path to cpptraj's sugar name map, which defines every PDB sugar
    residue name prepareforleap can convert to GLYCAM.

    cpptraj looks for it in $CPPTRAJHOME/dat, but CPPTRAJHOME isn't set in
    our environment (cpptraj then silently falls back to a smaller built-in
    list), so look in the usual install locations and pass the file to
    cpptraj explicitly via `resmapfile`.
    """
    prefixes = [os.environ.get("CPPTRAJHOME"), os.environ.get("AMBERHOME")]
    prefixes.append(os.environ.get("CONDA_PREFIX"))
    cpptraj = shutil.which("cpptraj")
    if cpptraj:
        prefixes.append(os.path.dirname(os.path.dirname(cpptraj)))
    for prefix in filter(None, prefixes):
        for sub in ("dat", os.path.join("AmberTools", "src", "cpptraj", "dat")):
            path = os.path.join(prefix, sub, SUGAR_MAP_FILENAME)
            if os.path.isfile(path):
                return path
    raise FileNotFoundError(
        f"Couldn't find cpptraj's {SUGAR_MAP_FILENAME} (searched "
        "CPPTRAJHOME, AMBERHOME, CONDA_PREFIX and the cpptraj install prefix).",
    )


def read_sugar_resnames(sugar_map_path):
    """PDB residue names in the first section of cpptraj's sugar map."""
    names = set()
    with open(sugar_map_path) as f:
        for line in f:
            if not line.strip():
                break  # the first section ends at the first blank line
            if not line.startswith("#"):
                names.add(line.split()[0])
    return names


def get_ligand_template(templates_dir, resname, logger=None):
    """
    Looks up resname in templates_dir's manifest.json (see
    assets/ligand_templates/) - a
    small, static, checked-in set of published AMBER residue templates
    (a .prep file plus whatever .frcmod file(s) it needs) for ligands
    someone has already parameterized, e.g. GTP from
    amber.manchester.ac.uk. There's no charge/atom-type derivation output (see
    ligand_param_cache.py): these files are the finished parameters,
    reused as-is on every run, not computed once and memoized.

    Returns None (a plain miss, not an error) if templates_dir is falsy,
    doesn't exist, or has no manifest entry for resname - callers fall
    back to the antechamber/AM1-BCC track for any ligand without a
    template on file. Otherwise returns
    {"prep": <abs path>, "prep_unit_name": <str>, "frcmods": [<abs path>, ...],
    "atom_renames": {<PDB name>: <template name>, ...}}. atom_renames lets a
    ligand reuse another ligand's template, e.g. GNP (GppNHp) loaded as GTP
    by renaming its bridging N3B to O3B; it's empty for most entries.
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
        "atom_renames": entry.get("atom_renames", {}),
    }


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
            system_dir_with_chain_info,
            pdb_with_chain_info_type.filename(),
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


STANDARD_AA = {
    "ALA",
    "ARG",
    "ASN",
    "ASP",
    "ASH",
    "CYS",
    "CYM",
    "CYX",
    "GLN",
    "GLU",
    "GLH",
    "GLY",
    "HIS",
    "HID",
    "HIE",
    "HIP",
    "ILE",
    "LEU",
    "LYS",
    "LYN",
    "MET",
    "PHE",
    "PRO",
    "SER",
    "THR",
    "TRP",
    "TYR",
    "VAL",
}

# Phosphorylated residues (dianionic, -2), kept as-is rather than
# substituted back to SER/THR/TYR by PDBFixer - a phosphate in a deposited
# model is a real covalent modification. tleap types them from
# leaprc.phosaa19SB, whose atom names match the PDB's (OG/OG1/OH, P,
# O1P-O3P) and which carries their ff19SB CMAP.
PHOSPHO_AA = {"SEP", "TPO", "PTR"}

# Every residue that is part of a protein chain - what chain-walking steps
# (capping, break detection, renumbering) must treat as polymer.
PROTEIN_RESNAMES = STANDARD_AA | PHOSPHO_AA

WATER_RESNAMES = {"HOH", "WAT"}

# PDB-deposition resnames (bare element symbol, or the PDB's own 2-4 char
# ion code) for the monatomic ions AmberTools' atomic_ions.lib recognizes
# directly by name - i.e. tleap loads these with no warning, same as the
# Na+/Cl- this pipeline adds itself for neutralization. Anything NOT in
# this set (or STANDARD_AA/WATER_RESNAMES/the declared ligand) has no
# tleap template at all and gets stripped as an unwanted heterogen (see
# remove_unwanted_heterogens in fix_pdb's resources) rather than crashing
# tleap's final parameter check with "does not have a type".
KNOWN_IONS = {
    "AG",
    "AL",
    "BA",
    "BR",
    "BE",
    "CA",
    "CD",
    "CE",
    "CL",
    "CO",
    "CR",
    "CS",
    "CU",
    "CU1",
    "DY",
    "ER",
    "EU",
    "F",
    "FE",
    "FE2",
    "GD",
    "GD3",
    "HG",
    "IN",
    "IOD",
    "K",
    "LA",
    "LI",
    "LU",
    "MG",
    "MN",
    "NA",
    "NH4",
    "NI",
    "ND",
    "PB",
    "PD",
    "PR",
    "PT",
    "RB",
    "RA",
    "SM",
    "SR",
    "SN",
    "TB",
    "TL",
    "TH",
    "TM",
    "Y",
    "YB",
    "YB2",
    "ZN",
    "ZR",
}


def _distance(a, b):
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5


# Zn-coordinating atoms -> cutoff (A), keyed by parent residue name. A real
# Zn-S bond is ~2.3 A and a Zn-N(His) bond ~2.0-2.1 A.
ZN_LIGAND_CUTOFFS = {
    ("CYS", "SG"): 2.6,
    ("HIS", "ND1"): 2.5,
    ("HIS", "NE2"): 2.5,
}

# Every name a Cys/His can have in this pipeline: the PDB name before
# protonate.py runs, and the protonation state it assigns.
ZN_LIGAND_PARENT = {
    "CYS": "CYS",
    "CYM": "CYS",
    "HIS": "HIS",
    "HID": "HIS",
    "HIE": "HIS",
}


def find_zinc_sites(pdb_lines):
    """
    The Cys/His atoms coordinating each Zn, read from PDB text lines.

    Returns one dict per Zn residue, in file order:
        {"key": (chain, resnum), "index": i, "ligands": [ligand, ...]}
    and each ligand is
        {"key": (chain, resnum), "index": i, "resname": "CYM",
         "parent": "CYS", "atom": "SG", "distance": 2.42}

    "index" is the residue's 0-based position in the file, counting a new
    residue whenever (resname, chain, resnum, insertion code) changes. That
    is how tleap numbers the residues of a unit read with loadpdb, so
    index + 1 is the residue's tleap number, which `bond` lines need. It
    can differ from the PDB residue number (caps, chains numbered from 1,
    glycans).

    Every altloc position of an atom is checked; the closest one counts.
    A residue with an atom on two Zn appears in both sites' ligand lists.
    """
    zincs, atoms = [], {}
    index, residue_id = -1, None
    for line in pdb_lines:
        if not line.startswith(("ATOM", "HETATM")):
            continue
        this_residue = (line[17:20], line[21], line[22:27])
        if this_residue != residue_id:
            index += 1
            residue_id = this_residue
        xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        resname = line[17:20].strip()
        name = line[12:16].strip()
        key = (line[21], int(line[22:26]))
        if resname == "ZN":
            zincs.append({"key": key, "index": index, "xyz": xyz})
            continue
        parent = ZN_LIGAND_PARENT.get(resname)
        if (parent, name) in ZN_LIGAND_CUTOFFS:
            atom = atoms.setdefault(
                (key, name),
                {"key": key, "index": index, "resname": resname,
                 "parent": parent, "atom": name, "positions": []},
            )
            atom["positions"].append(xyz)

    sites = []
    for zn in zincs:
        ligands = []
        for atom in atoms.values():
            cutoff = ZN_LIGAND_CUTOFFS[(atom["parent"], atom["atom"])]
            d = min(_distance(p, zn["xyz"]) for p in atom["positions"])
            if d < cutoff:
                ligand = {k: v for k, v in atom.items() if k != "positions"}
                ligand["distance"] = d
                ligands.append(ligand)
        ligands.sort(key=lambda lig: lig["index"])
        sites.append({"key": zn["key"], "index": zn["index"], "ligands": ligands})
    return sites


def split_residue_lines(lines, resname):
    """
    Splits PDB lines into (kept, removed): removed is every ATOM/HETATM line
    of residue `resname`, kept is everything else minus CONECT records.
    CONECT is dropped because its atom serials point at the removed atoms
    (OpenMM writes CONECT for any non-standard residue, e.g. a ligand), and
    nothing downstream needs it - pdb4amber and tleap find bonds from the
    residue templates and disulfide distances.
    """
    kept, removed = [], []
    for line in lines:
        if line.startswith(("ATOM", "HETATM")) and line[17:20].strip() == resname:
            removed.append(line)
        elif not line.startswith("CONECT"):
            kept.append(line)
    return kept, removed
