"""
Ligand auto-detection helper specific to the process_row step.

Moved here from python/mdflow/utils.py - it's only used by
process_row.py, so it lives next to it in this module's resources/
folder.
"""

import json
import os

from mdflow.utils import KNOWN_IONS, STANDARD_AA, WATER_RESNAMES


def detect_templated_ligand_resname(pdb_path, templates_dir, logger=None):
    """
    Scans pdb_path's HETATM records for a resname covered by
    templates_dir's manifest.json (see get_ligand_template in
    mdflow.utils), for CSV rows that leave ligand_resname blank. This only
    works for the static-template track: recognizing "this HETATM has a
    template" needs nothing but its resname, unlike the
    antechamber/AM1-BCC fallback track, which still needs an explicit
    ligand_resname (and ligand_smiles) since a protonation state/bond-
    order assignment can't be inferred from coordinates alone - see
    protonate_ligand.py.

    Returns None (not an error, just nothing to auto-detect) if
    templates_dir is falsy, has no manifest, or no HETATM resname in the
    file (after excluding water/standard amino acids/tleap's own known
    monatomic ions - none of those need this pipeline's ligand handling)
    matches a manifest entry. Raises ValueError if more than one distinct
    HETATM resname matches - this pipeline parameterizes a single ligand
    per row, so an ambiguous auto-detection needs the CSV's
    ligand_resname to disambiguate explicitly rather than silently
    guessing which one was meant.
    """
    if not templates_dir:
        return None
    manifest_path = os.path.join(templates_dir, "manifest.json")
    if not os.path.isfile(manifest_path):
        return None
    with open(manifest_path) as f:
        manifest = json.load(f)
    if not manifest:
        return None

    excluded = STANDARD_AA | WATER_RESNAMES | KNOWN_IONS
    found = set()
    with open(pdb_path) as f:
        for line in f:
            if not line.startswith("HETATM") or len(line) < 20:
                continue
            resname = line[17:20].strip()
            if resname in excluded:
                continue
            if resname in manifest:
                found.add(resname)

    if not found:
        return None
    if len(found) > 1:
        raise ValueError(
            f"Multiple HETATM residues with a static AMBER template were "
            f"found in {pdb_path!r} ({sorted(found)}) - set ligand_resname "
            "explicitly in the CSV to disambiguate; auto-detection only "
            "applies when exactly one templated ligand is present.",
        )
    (resname,) = found
    if logger is not None:
        logger.info(
            f"Auto-detected ligand_resname={resname!r} from a static AMBER "
            "template match (no ligand_resname was set in the CSV for "
            "this row).",
        )
    return resname
