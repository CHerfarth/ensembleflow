#!/usr/bin/env python3
"""
Runs cpptraj prepareforleap once for the whole system, glycans included
(protonate merged them back before reduce). It renames disulfide Cys to
CYX and sugars to GLYCAM names, renumbers residues 1..N and writes the
disulfides and glycan linkages as tleap bond lines, stored in
system_data["leap_bond_lines"] (the output PDB has no CONECT records).

The glycan linkages are found from geometry, so the protein heavy atoms
must not have moved since extract_glycans (FastRelax off; merge_glycans.py
refuses FastRelax with glycans).
"""

import logging
import math
import os
import traceback

from ensembleflow import utils
from ensembleflow.filenames import PDBType
from ensembleflow.prepareforleap import (
    is_disulfide,
    read_bond_lines,
    run_prepareforleap,
)
from ensembleflow.step import PipelineStep

logger = logging.getLogger(__name__)

DISULFIDE_CUTOFF = 2.5  # Angstrom, prepareforleap's default disulfidecut


def count_sg_pairs(pdb_path):
    """Cys SG pairs within DISULFIDE_CUTOFF: what prepareforleap should bond."""
    sg = []
    with open(pdb_path) as f:
        for line in f:
            if (
                line.startswith(("ATOM", "HETATM"))
                and line[17:20] in ("CYS", "CYX")
                and line[12:16].strip() == "SG"
            ):
                sg.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return sum(
        math.dist(sg[i], sg[j]) <= DISULFIDE_CUTOFF
        for i in range(len(sg))
        for j in range(i + 1, len(sg))
    )


def check_c_termini(pdb_path):
    """Every residue with OXT must be followed by a TER, or tleap fails."""
    c_terminus = None
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("TER"):
                c_terminus = None
            elif line.startswith(("ATOM", "HETATM")):
                residue = line[17:27]
                if c_terminus and residue != c_terminus:
                    raise ValueError(
                        f"No TER after C-terminus {c_terminus.strip()} in {pdb_path}; "
                        "tleap would fail with 'OXT does not have a type'",
                    )
                if line[12:16].strip() == "OXT":
                    c_terminus = residue


def prepare_for_leap(system_dir, output_dir, config):
    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        ter_pdb = utils.get_pdb_filepath(system_dir, PDBType.WITH_TER)
        prepared_pdb = utils.get_pdb_filepath(output_dir, PDBType.PREPARED)
        leap_file = os.path.join(output_dir, "prepareforleap_bonds.leap")
        problems_file = os.path.join(output_dir, "prepareforleap_problems.txt")

        system_data = utils.get_system_data(output_dir)
        # Set by protonate's merge_glycans.py.
        has_glycans = system_data["has_glycans"]

        if has_glycans:
            glycan_residues = system_data["glycan_residues"]
            logger.info(f"{len(glycan_residues)} glycan residue(s) in {ter_pdb}")
            sugar_flags = f"resmapfile {utils.find_sugar_map()}"
        else:
            logger.info("No glycans for this system")
            sugar_flags = "nosugars"

        run_prepareforleap(
            ter_pdb,
            prepared_pdb,
            leap_file,
            output_dir,
            flags=(
                f"noh nohisdetect keepaltloc highestocc {sugar_flags} "
                f"problemout {problems_file}"
            ),
        )

        if os.path.isfile(problems_file) and os.path.getsize(problems_file) > 0:
            with open(problems_file) as f:
                for line in f:
                    logger.warning(f"  prepareforleap: {line.rstrip()}")

        check_c_termini(prepared_pdb)

        bond_lines = read_bond_lines(leap_file)
        ss_lines = [b for b in bond_lines if is_disulfide(b)]
        glycan_lines = [b for b in bond_lines if not is_disulfide(b)]

        expected_ss = count_sg_pairs(ter_pdb)
        if len(ss_lines) != expected_ss:
            raise ValueError(
                f"{expected_ss} Cys SG pair(s) within {DISULFIDE_CUTOFF} A but "
                f"prepareforleap wrote {len(ss_lines)} S-S bond line(s); the "
                "missing ones would be absent from the topology.",
            )

        if has_glycans:
            # Each sugar is linked through its C1.
            n_c1 = sum(".C1" in b for b in glycan_lines)
            if n_c1 < len(glycan_residues):
                raise ValueError(
                    f"{len(glycan_residues)} glycan residue(s) but only {n_c1} "
                    "linkage(s) through C1 were found - a sugar is unlinked or "
                    "too far from its partner atom (did the protein move?).",
                )

        logger.info(
            f"prepareforleap: {len(ss_lines)} S-S bond(s), "
            f"{len(glycan_lines)} glycan linkage(s)",
        )
        for b in bond_lines:
            logger.info(f"  {b}")

        system_data["leap_bond_lines"] = bond_lines
        utils.dump_system_data(output_dir, system_data)

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed processing {name}: {e}")
        logger.error(traceback.format_exc())
        raise

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


class PrepareForLeap(PipelineStep):
    def check_required_files(self, system_dir, args):
        return utils.system_data_present(system_dir) and utils.pdb_present(
            system_dir,
            pdb_type=PDBType.WITH_TER,
        )

    def run(self, system_dir, output_dir, config, args):
        prepare_for_leap(system_dir, output_dir, config)


if __name__ == "__main__":
    PrepareForLeap().execute()
