"""
HETATM-ligand extraction helper specific to the extract_ligand step.

Moved here from python/mdflow/utils.py - it's only used by
extract_ligand.py, so it lives next to it in this folder. (Both will move
into modules/ligand_parameterization/<step>/resources/ together
whenever that module is converted to per-step modules.)
"""


def extract_hetatm_residue(pdb_path, resname, out_path, logger=None):
    """
    Writes the HETATM records for the first (chain_id, resSeq) instance of
    `resname` found in pdb_path out to out_path as a minimal standalone
    PDB. Returns the number of distinct residue instances of `resname`
    found in the source file, so callers can warn when a ligand code
    appears more than once (e.g. two bound copies) - only the first
    instance is extracted; multi-copy ligands aren't supported yet.
    """
    resname = resname.strip()
    instances = []
    kept_lines = []
    kept_key = None
    with open(pdb_path) as f:
        for line in f:
            if not line.startswith("HETATM") or len(line) < 26:
                continue
            if line[17:20].strip() != resname:
                continue
            key = (line[21], line[22:26])
            if key not in instances:
                instances.append(key)
            if kept_key is None:
                kept_key = key
            if key == kept_key:
                kept_lines.append(line)

    if len(instances) > 1 and logger is not None:
        logger.warning(
            f"  Ligand resname {resname!r} appears at {len(instances)} "
            f"distinct positions {instances}; using only the first "
            f"{kept_key} - multi-copy ligands aren't supported yet.",
        )

    with open(out_path, "w") as f:
        f.writelines(kept_lines)
        f.write("END\n")

    return len(instances)
