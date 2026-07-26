from enum import Enum

SYSTEM_DATA = "system_data.pkl"
LOG = "log.log"
TRAJECTORY_STATS = "stats.csv"
PRMTOP = "system.prmtop"
INPCRD = "system.inpcrd"


class PDBType(Enum):
    ORIGINAL = "0_original"
    FIXED = "1_post_pdb_fixer"
    RELAXED = "2_post_fast_relax"
    PROPKA = "3_post_propka"
    REDUCED = "4_reduced_noH" #was with hydrogens
    WITH_SOLVENT = "5_tleap_solvated"
    ENERGY_MINIMIZED = "6_energy_minimized"
    AFTER_NVT = "7_after_nvt"
    AFTER_NPT = "8_after_npt"
    DRY_PROD = "9_dry_prod" #not applicable currently, we write dcd w water but anyway the prod pdb's initial state is simply the npt pdb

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
