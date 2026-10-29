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


def extract_glycan_residues(pdb_path, sugar_resnames, out_path):
    """
    Writes every HETATM whose residue name is in sugar_resnames to out_path,
    one TER per residue. Returns [(resname, chain, resnum), ...] in file order.
    """
    out_lines, residues, last = [], [], None
    with open(pdb_path) as f:
        for line in f:
            if not line.startswith("HETATM"):
                continue
            if line[17:20].strip() not in sugar_resnames:
                continue
            key = (line[17:20].strip(), line[21], line[22:27].strip())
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
    return residues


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
        residues = extract_glycan_residues(
            original_pdb_path,
            sugar_resnames,
            glycans_path,
        )

        if not residues:
            logger.info("No glycan residues in the input; nothing to extract.")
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
