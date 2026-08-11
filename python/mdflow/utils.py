import json
import logging
import os
import pickle
import shutil

import numpy as np
import openmm
import pandas as pd
import parmed as pmd
import yaml
from mdflow.filenames import (
    INPCRD,
    LOG,
    PRMTOP,
    SYSTEM_DATA,
    TRAJECTORY_STATS,
    CheckpointType,
    PDBType,
    TrajectoryType,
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
        # keepIds=True - PDBFile.writeFile defaults to renaming chains
        # purely by position (chr('A' + index)), discarding the topology's
        # actual chain.id whenever a chain has been removed or reordered
        # upstream (e.g. fix_pdb's chain filtering). Independent of
        # add_chain_info below - AmberPrmtopFile topologies have no real
        # chain concept to lose, but every other (non-AMBER) write still
        # depends on this.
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
    """
    AmberPrmtopFile topologies (used for every write after solvate/tleap)
    have no chain concept, so their PDB output loses chain letters
    entirely. Recovers them from an earlier, chain-correct PDB that has
    the exact same atom count/order - pmd.tools.addPDB matches atoms
    positionally, not by residue/atom ID, so pdb_with_chain_info_path
    must be a post-solvation file (PDBType.WITH_SOLVENT), not the
    pre-solvation PDBType.REDUCED - the latter is missing the water/ion
    atoms the prmtop includes and would fail to line up.
    """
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


print("File copied successfully!")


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


def chains_needing_caps(fixer):
    """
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
    """
    cap_n, cap_c = [], []

    for chain in fixer.topology.chains():
        residues = list(chain.residues())
        if not residues:
            continue
        if not any(r.name.upper() in STANDARD_AA for r in residues):
            continue
        sequence = next(
            (s for s in fixer.sequences if s.chainId == chain.id), None,
        )
        if sequence is None or not sequence.residues:
            continue

        first = residues[0]
        if first.name.upper() != sequence.residues[0].upper():
            cap_n.append((chain.id, first))

        last = residues[-1]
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

    Only polymer chains (containing at least one standard amino acid) are
    considered. A PDB chain letter isn't unique to one Topology Chain
    object - OpenMM starts a new Chain after each TER record, so a
    solvent block deposited under the same one-letter ID as its adjacent
    polymer (e.g. waters numbered under chain "I" after protein chain
    "I") is a second, separate chain object with a matching .id. Without
    this filter, that solvent chain's own (unrelated, often huge) residue
    numbering span would be compared against the polymer's SEQRES length
    and could be flagged in the polymer chain's place.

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
