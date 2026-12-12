from enum import Enum

SYSTEM_DATA = "system_data.pkl"
LOG = "log.log"
TRAJECTORY_STATS = "stats.csv"
PRMTOP = "system.prmtop"
INPCRD = "system.inpcrd"
LIGAND_MOL2 = "ligand.mol2"
LIGAND_FRCMOD = "ligand.frcmod"
GLYCANS_RAW = "glycans_raw.pdb"


class PDBType(Enum):
    ORIGINAL = "00_original"
    FIXED = "01_post_pdb_fixer"
    CAPPED = "02_capped"
    RELAXED = "03_post_fast_relax"
    RENUMBERED = "04a_renumbered"
    REDUCE_FLIP = "04b_reduce_flip"
    PROPKA = "04c_post_propka"
    LIGAND_STRIPPED = "04d_ligand_stripped"
    WITH_TER = "04e_with_ter"
    PDB4AMBER = "05_pdb4amber"
    GLYCAN_MERGED = "05a_glycans_merged"
    GLYCAM = "05b_glycam"
    ZAFF = "05c_zaff"
    WITH_SOLVENT = "06_tleap_solvated"
    ENERGY_MINIMIZED = "07_energy_minimized"
    AFTER_NVT = "08_after_nvt"
    AFTER_NPT = "09_after_npt"
    DRY_PROD = "10_dry_prod"

    def filename(self):
        return self.value + ".pdb"


class LigandPDBType(Enum):
    RAW = "ligand_00_raw"
    PROTONATED = "ligand_01_protonated"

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
