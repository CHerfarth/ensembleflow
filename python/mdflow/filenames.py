from enum import Enum

# --- Used during simulation ---
SYSTEM_DATA = "system_data.pkl"
LOG = "log.log"
TRAJECTORY_STATS = "stats.csv"

# --- Used for grouping after simulation ---
PDB_FOLDER = "pdbs"
TRAJ_FOLDER = "trajectories"
CHECK_FOLDER = "checkpoints"
STATS_FOLDER = "stats"
LOG_FOLDER = "logs"
DATA_FOLDER = "system_data"
OTHER_FOLDER = "other"


class PDBType(Enum):
    ORIGINAL = "original"
    FIXED = "after_pdb_fixer"
    RELAXED = "after_fast_relax"
    WITH_HYDROGENS = "with_hydrogens"
    WITH_SOLVENT = "with_solvent"
    ENERGY_MINIMIZED = "energy_minimized"
    AFTER_NVT = "after_nvt"
    AFTER_NPT = "after_npt"
    DRY_PROD = "dry_prod"

    def filename(self):
        return self.value + ".pdb"


class CheckpointType(Enum):
    AFTER_ENERGY_MINIMIZATION = "after_energy_minimization"
    AFTER_EQUILIBRATION = "after_equilibration"
    AFTER_PRODUCTION = "after_production"

    def filename(self):
        return self.value + ".chk"


class TrajectoryType(Enum):
    NVT = "nvt"
    NPT = "npt"
    PRODUCTION = "prod"

    def filename(self):
        return self.value + ".dcd"
