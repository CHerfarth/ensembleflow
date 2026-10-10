from __future__ import annotations

import json
import logging
import os
import pickle
import re
import shutil
import sys

import numpy as np
import openmm
import pandas as pd
import parmed as pmd
import yaml
from mdflow.filenames import (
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

    properties = {"DeterministicForces": "true", "Precision": "double"}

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
        return pickle.load(f) #not sure of this should be pickle or chk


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

WATER_RESNAMES = {"HOH", "WAT"}

# PDB-deposition resnames (bare element symbol, or the PDB's own 2-4 char
# ion code) for the monatomic ions AmberTools' atomic_ions.lib recognizes
# directly by name - i.e. tleap loads these with no warning, same as the
# Na+/Cl- this pipeline adds itself for neutralization. Anything NOT in
# this set (or STANDARD_AA/WATER_RESNAMES/the declared ligand) has no
# tleap template at all and gets stripped as an unwanted heterogen (see
# strip_unwanted_hetatms in fix_pdb's resources) rather than crashing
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
