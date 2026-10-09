"""
Ligand-parameter file helpers specific to the solvate (prepare_tleap)
step.

Moved here from python/mdflow/utils.py - they're only used by
prepare_tleap.py, so they live next to it in this module's resources/
folder.
"""

import os

from mdflow.utils import get_ligand_frcmod_filepath, get_ligand_mol2_filepath


def ligand_params_present(system_dir):
    return os.path.isfile(get_ligand_mol2_filepath(system_dir)) and os.path.isfile(
        get_ligand_frcmod_filepath(system_dir),
    )
