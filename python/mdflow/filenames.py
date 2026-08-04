from enum import Enum

SYSTEM_DATA = "system_data.pkl"
LOG = "log.log"
TRAJECTORY_STATS = "stats.csv"
PRMTOP = "system.prmtop"
INPCRD = "system.inpcrd"


class PDBType(Enum):
    ORIGINAL = "original"
    FIXED = "after_pdb_fixer"
    CAPPED = "capped"
    RELAXED = "after_fast_relax"
    PROTONATED = "protonated"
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
