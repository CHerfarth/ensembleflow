from enum import Enum

SYSTEM_DATA = "system_data.pkl"
ORIGINAL_PDB = "original.pkl"
LOG = "log.log"
ENERGY_MINIMIZED_PDB = "energy_minimized_system.pdb"
EQUILIBRATED_PDB = "equilibrated_system.pdb"
ENERGY_MINIMIZED_AND_DRY_PDB = "energy_minimized_and_dry_system.pdb"
TRAJECTORY = "traj.dcd"
TRAJECTORY_STATS = "stats.csv"
CHECKPOINT = "checkpoint.chk"
PDB = "pdb.pdb"


class PDBType(Enum):
    ORIGINAL = "original"
    FIXED = "after_pdb_fixer"
    RELAXED = "after_fast_relax"
    WITH_HYDROGENS = "with_hydrogens"
    WITH_SOLVENT = "with_solvent"
    ENERGY_MINIMIZED = "energy_minimized"
