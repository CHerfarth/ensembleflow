import json
import logging
import os
import pickle
import shutil

import numpy as np
import openmm
import pandas as pd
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


def write_to_pdb_file(system_dir, pdb_type: PDBType, topology, positions):
    path = os.path.join(system_dir, pdb_type.filename())
    with open(path, "w") as f:
        # keepIds=True - PDBFile.writeFile defaults to renaming chains
        # purely by position (chr('A' + index)), discarding the topology's
        # actual chain.id whenever a chain has been removed or reordered
        # upstream (e.g. fix_pdb's chain filtering).
        PDBFile.writeFile(topology, positions, f, keepIds=True)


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
TERMINAL_OXYGENS = {"OXT", "OT", "OT1", "OT2"}


def find_unresolved_termini(topology):
    """
    Biskit-style heuristic: a chain's first protein residue is an
    unresolved N-terminus if its PDB residue number is > 1 (implying
    upstream residues exist in the real protein but aren't in this
    structure); its last protein residue is an unresolved C-terminus if it
    carries no terminal carboxylate oxygen (OXT/OT/OT1/OT2). This is a
    guess based on numbering/atom presence, not certainty - it flags
    likely truncated constructs, not genuine biological chain ends vs.
    fragment boundaries.

    Returns (cap_n, cap_c), each a list of (chain_id, residue) tuples where
    residue is the topology's own Residue object for the chain currently
    passed in - callers needing to persist this across a topology rebuild
    should extract (chain_id, int(residue.id)) rather than keep the
    residue object itself.
    """
    cap_n, cap_c = [], []

    for chain in topology.chains():
        protein_residues = [
            r for r in chain.residues() if r.name.upper() in STANDARD_AA
        ]
        if not protein_residues:
            continue

        first = protein_residues[0]
        if first.name.upper() != "ACE":
            try:
                if int(first.id) > 1:
                    cap_n.append((chain.id, first))
            except ValueError:
                pass

        last = protein_residues[-1]
        if last.name.upper() != "NME":
            atom_names = {a.name for a in last.atoms()}
            if not (atom_names & TERMINAL_OXYGENS):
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


ARTIFACT_SEQADV_TERMS = ("CLONING ARTIFACT", "EXPRESSION TAG")


def parse_dbref_seqadv(pdb_path):
    """
    Parse DBREF and SEQADV records directly from the raw PDB text - neither
    PDBFixer nor OpenMM's PDB reader exposes either. DBREF's column layout
    here is verified against gemmi's PDB parser; SEQADV's free-text
    conflict field position is not independently verified against a column
    boundary, so it's matched by substring search instead, which is robust
    regardless of exact column uncertainty. Only handles single-line DBREF
    records, not the DBREF1/DBREF2 continuation format used when the
    database ID code is too long to fit.

    Returns:
        dbref_range: {chain_id: (min_seqBegin, max_seqEnd)} - the PDB-numbered
            range DBREF states is part of the tracked biological sequence,
            per chain. Multiple DBREF segments for one chain are merged to
            their overall min/max.
        artifact_residues: {(chain_id, seq_num)} - residues SEQADV flags as
            a cloning artifact or expression tag.
    """
    dbref_range = {}
    artifact_residues = set()

    with open(pdb_path) as f:
        for line in f:
            record = line[:6]

            if record == "DBREF ":
                try:
                    chain_id = line[11:13].strip()
                    seq_begin = int(line[14:18].strip())
                    seq_end = int(line[20:24].strip())
                except (ValueError, IndexError):
                    continue
                if chain_id in dbref_range:
                    lo, hi = dbref_range[chain_id]
                    dbref_range[chain_id] = (min(lo, seq_begin), max(hi, seq_end))
                else:
                    dbref_range[chain_id] = (seq_begin, seq_end)

            elif record == "SEQADV":
                if any(term in line.upper() for term in ARTIFACT_SEQADV_TERMS):
                    tokens = line.split()
                    if len(tokens) >= 5:
                        chain_id = tokens[3]
                        try:
                            seq_num = int(tokens[4])
                        except ValueError:
                            continue
                        artifact_residues.add((chain_id, seq_num))

    return dbref_range, artifact_residues


def chain_numbering_is_sequential(fixer, chain):
    """
    True only if every internal gap between structurally consecutive
    present residues in this chain has a PDB-number jump that exactly
    matches PDBFixer's own missingResidues count at that position (0 where
    there's no entry). missing_residue_positions() reconstructs a terminal
    group's PDB numbers by stepping +1 (or -num_missing) from one flanking
    residue - only valid if "each residue advances the PDB number by
    exactly 1, and a missing residue also costs exactly 1" actually holds
    throughout the chain. A numbering convention with built-in gaps
    unrelated to unresolved density (e.g. trypsin's chymotrypsinogen-based
    numbering, which skips 35-36, 68, 126, 205-208 with nothing missing
    there) breaks that pattern, and this catches it directly by checking
    the chain against itself - no DBREF/SEQRES comparison involved, since
    DBREF's range is expected to differ from SEQRES's length whenever
    there's a genuine artifact to filter (that's not a numbering problem).
    Returns False (not "unknown") whenever it can't be verified, e.g. a
    non-numeric id from an insertion code.
    """
    chain_residues = list(chain.residues())
    for k in range(1, len(chain_residues)):
        try:
            before_id = int(chain_residues[k - 1].id)
            after_id = int(chain_residues[k].id)
        except ValueError:
            return False
        numeric_gap = after_id - before_id - 1
        missing_count = len(fixer.missingResidues.get((chain.index, k), []))
        if numeric_gap != missing_count:
            return False
    return True


def missing_residue_positions(chain, index, num_missing):
    """
    Approximate the PDB residue numbers a PDBFixer missingResidues insertion
    point covers, from the PDB ids of the residues already present
    immediately before/after it. Assumes sequential integer numbering
    across the gap - only valid when chain_numbering_is_sequential() has
    confirmed it for this chain.
    """
    chain_residues = list(chain.residues())
    before_id = None
    after_id = None
    if index > 0:
        try:
            before_id = int(chain_residues[index - 1].id)
        except ValueError:
            before_id = None
    if index < len(chain_residues):
        try:
            after_id = int(chain_residues[index].id)
        except ValueError:
            after_id = None

    if before_id is not None:
        start = before_id + 1
    elif after_id is not None:
        start = after_id - num_missing
    else:
        return []

    return list(range(start, start + num_missing))
