"""
Ligand-parameter file helpers specific to the solvate (prepare_tleap)
step.

Moved here from python/ensembleflow/utils.py - they're only used by
prepare_tleap.py, so they live next to it in this module's resources/
folder.
"""

import os

from ensembleflow.utils import get_ligand_frcmod_filepath, get_ligand_mol2_filepath


def ligand_params_present(system_dir):
    return os.path.isfile(get_ligand_mol2_filepath(system_dir)) and os.path.isfile(
        get_ligand_frcmod_filepath(system_dir),
    )


def write_heavy_atom_pdb(src_path, dst_path, atom_renames=None):
    """
    Copies src_path to dst_path without hydrogens (their names don't match
    the .prep templates; tleap rebuilds them) and applies atom_renames.
    Returns (n_dropped_hydrogens, n_renamed_atoms).
    """
    atom_renames = atom_renames or {}
    n_dropped = n_renamed = 0
    with open(src_path) as src, open(dst_path, "w") as dst:
        for line in src:
            if line.startswith(("ATOM", "HETATM")):
                element = line[76:78].strip() if len(line) >= 78 else ""
                if not element:
                    element = line[12:16].strip().lstrip("0123456789")[:1]
                if element.upper() in ("H", "D"):
                    n_dropped += 1
                    continue
                name = line[12:16].strip()
                if name in atom_renames:
                    new = atom_renames[name]
                    line = line.rstrip("\n").ljust(80)
                    line = (
                        line[:12]
                        + f" {new:<3}"[:4]
                        + line[16:76]
                        + f"{new[0]:>2}"
                        + line[78:]
                    ).rstrip() + "\n"
                    n_renamed += 1
            dst.write(line)
    return n_dropped, n_renamed
