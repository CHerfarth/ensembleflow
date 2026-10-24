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


def write_heavy_atom_pdb(src_path, dst_path):
    """
    Copies src_path to dst_path minus its hydrogens, returning how many
    were dropped. Used for static-template ligands: deposited hydrogens
    follow the PDB's naming (H5'', HO3', HN1, ...), which doesn't match the
    community .prep files' own (H5'2, H3T, H1, ...), and tleap fails on
    any atom it can't find in the template. Dropping them lets tleap
    rebuild every hydrogen from the template instead.
    """
    n_dropped = 0
    with open(src_path) as src, open(dst_path, "w") as dst:
        for line in src:
            if line.startswith(("ATOM", "HETATM")):
                element = line[76:78].strip() if len(line) >= 78 else ""
                if not element:
                    # no element column - fall back to the atom name's
                    # first letter, skipping a leading digit (e.g. "1H5'")
                    element = line[12:16].strip().lstrip("0123456789")[:1]
                if element.upper() in ("H", "D"):
                    n_dropped += 1
                    continue
            dst.write(line)
    return n_dropped
