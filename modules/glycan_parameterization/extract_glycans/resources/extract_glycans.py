#!/usr/bin/env python3
"""
Pulls the glycan residues' HETATM records out of the original, untouched
input PDB, so they can bypass the protein track and be merged back in
after clean (see prepare_glycans.py).

The protein track can't carry them: fix_pdb's remove_unwanted_heterogens
removes every heterogen it has no template for, sugars included.

A glycan residue is any HETATM whose residue name is in cpptraj's sugar
map, i.e. exactly the sugars prepareforleap knows how to convert to
GLYCAM. Atoms are written unchanged (coordinates are what prepareforleap
uses to find the linkages), one TER per residue.

Systems without glycans pass through with system_data["has_glycans"] = False.
"""

import logging
import traceback

from mdflow import utils
from mdflow.filenames import PDBType
from mdflow.step import PipelineStep

logger = logging.getLogger(__name__)


BOND_CUTOFF = 2.0  # Å; glycosidic / N- / O-linkages are ~1.4-1.5 Å


def _xyz(line):
    return (float(line[30:38]), float(line[38:46]), float(line[46:54]))


def _residue_key(line):
    return (line[17:20].strip(), line[21], line[22:27].strip())


def attached_glycan_keys(lines, sugar_resnames, kept_chains):
    """
    Returns the set of sugar residue keys whose glycan tree is covalently
    attached to a residue of one of kept_chains.

    Sugars are grouped into trees by inter-residue atom contacts within
    BOND_CUTOFF; a tree is kept if any of its atoms is within BOND_CUTOFF of a
    non-sugar, non-water atom on a kept chain. Geometry rather than LINK
    records, since LINK is often missing, and rather than the sugar's chain
    ID, since glycans frequently carry their own chain letter (3UEZ: NAG I/J/K/L
    hang off protein chains A/B/C/D).

    Without this, glycans on chains the run drops reach prepareforleap with
    no protein partner and fail as "unrecognized linkage" / "incomplete
    sugar with no linkages".
    """
    sugar_atoms, anchor_atoms = [], []
    for line in lines:
        if not line.startswith(("ATOM", "HETATM")):
            continue
        resname = line[17:20].strip()
        if resname in sugar_resnames and line.startswith("HETATM"):
            sugar_atoms.append((_residue_key(line), _xyz(line)))
        elif line[21] in kept_chains and resname not in ("HOH", "WAT"):
            anchor_atoms.append(_xyz(line))

    # Spatial hash so this stays fast on large assemblies (3B2U has ~30 NAGs).
    def cell(p):
        return tuple(int(c // BOND_CUTOFF) for c in p)

    def near(p, grid):
        cx, cy, cz = cell(p)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for item, q in grid.get((cx + dx, cy + dy, cz + dz), ()):
                        if sum((a - b) ** 2 for a, b in zip(p, q)) <= BOND_CUTOFF**2:
                            yield item

    anchor_grid = {}
    for q in anchor_atoms:
        anchor_grid.setdefault(cell(q), []).append((None, q))
    sugar_grid = {}
    for key, q in sugar_atoms:
        sugar_grid.setdefault(cell(q), []).append((key, q))

    # Union-find over sugar residues bonded to each other.
    parent = {key: key for key, _ in sugar_atoms}

    def find(k):
        while parent[k] != k:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    anchored = set()
    for key, p in sugar_atoms:
        for other in near(p, sugar_grid):
            if other != key:
                parent[find(other)] = find(key)
        if any(True for _ in near(p, anchor_grid)):
            anchored.add(key)

    anchored_roots = {find(k) for k in anchored}
    return {k for k in parent if find(k) in anchored_roots}


def extract_glycan_residues(pdb_path, sugar_resnames, out_path, kept_chains):
    """
    Writes every sugar HETATM attached (via its glycan tree) to one of
    kept_chains to out_path, one TER per residue.
    Returns (kept, dropped): [(resname, chain, resnum), ...] in file order.
    """
    with open(pdb_path) as f:
        lines = f.readlines()
    if not kept_chains:
        # Same rule as fix_pdb: no ligand_chains/receptor_chains in the CSV
        # means every chain is kept, so any chain can anchor a glycan.
        kept_chains = {
            l[21] for l in lines if l.startswith(("ATOM", "HETATM"))
        }
    keep = attached_glycan_keys(lines, sugar_resnames, set(kept_chains))

    out_lines, residues, dropped, last = [], [], [], None
    for line in lines:
        if not line.startswith("HETATM"):
            continue
        if line[17:20].strip() not in sugar_resnames:
            continue
        key = _residue_key(line)
        if key not in keep:
            if key not in dropped:
                dropped.append(key)
            continue
        if key != last:
            if last is not None:
                out_lines.append("TER\n")
            residues.append(key)
            last = key
        out_lines.append(line)
    if out_lines:
        out_lines.append("TER\n")
    with open(out_path, "w") as f:
        f.writelines(out_lines + ["END\n"])
    return residues, dropped


def extract_glycans(system_dir, output_dir, config):
    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        system_data = utils.get_system_data(system_dir)

        sugar_map = utils.find_sugar_map()
        sugar_resnames = utils.read_sugar_resnames(sugar_map)
        logger.info(f"Sugar names from {sugar_map} ({len(sugar_resnames)} known)")

        original_pdb_path = utils.get_pdb_filepath(system_dir, PDBType.ORIGINAL)
        glycans_path = utils.get_glycans_raw_filepath(output_dir)
        kept_chains = list(system_data.get("ligand_chains", [])) + list(
            system_data.get("receptor_chains", []),
        )
        residues, dropped = extract_glycan_residues(
            original_pdb_path,
            sugar_resnames,
            glycans_path,
            kept_chains,
        )
        if dropped:
            logger.info(
                f"Dropped {len(dropped)} glycan residue(s) not attached to the "
                f"kept chains {kept_chains}: "
                + ", ".join(f"{r} {c}{n}" for r, c, n in dropped),
            )

        if not residues:
            logger.info("No glycan residues on the kept chains; nothing to extract.")
            system_data["has_glycans"] = False
            utils.dump_system_data(output_dir, system_data)
            return

        logger.info(f"Extracted {len(residues)} glycan residue(s) -> {glycans_path}")
        for resname, chain, resnum in residues:
            logger.info(f"  {resname} {chain} {resnum}")
        system_data["has_glycans"] = True
        system_data["glycan_residues"] = residues
        utils.dump_system_data(output_dir, system_data)

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed extracting glycans for {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


class ExtractGlycans(PipelineStep):
    def run(self, system_dir, output_dir, config, args):
        extract_glycans(system_dir, output_dir, config)
        logger.info("Glycan extraction complete.")


if __name__ == "__main__":
    ExtractGlycans().execute()
