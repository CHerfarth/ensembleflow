#!/usr/bin/env python3
"""
Merges the extracted glycans (if any) into the TER'd PDB and runs cpptraj
prepareforleap once for the whole system. It renames disulfide Cys to CYX
and sugars to GLYCAM names, renumbers residues 1..N and writes the
disulfides and glycan linkages as tleap bond lines, stored in
system_data["leap_bond_lines"] (the output PDB has no CONECT records).

The glycan linkages are found from geometry, so the protein heavy atoms
must not have moved since extract_glycans (FastRelax off).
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


def merge_glycans(protein_pdb_path, glycans_pdb_path, out_path):
    """
    Appends the glycan atoms (and their TERs, one per glycan tree) after the
    protein. Returns the glycan atom count.
    """
    with open(protein_pdb_path) as f:
        body = [ln for ln in f.read().splitlines() if not ln.startswith("END")]
    serial = max(int(ln[6:11]) for ln in body if ln.startswith(("ATOM", "HETATM")))

    glycan = []
    with open(glycans_pdb_path) as f:
        for line in f.read().splitlines():
            if line.startswith("HETATM"):
                serial += 1
                glycan.append(line[:6] + f"{serial:5d}" + line[11:])
            elif line.startswith("TER"):
                glycan.append("TER")

    with open(out_path, "w") as f:
        f.write("\n".join(body + glycan + ["END"]) + "\n")
    return sum(ln.startswith("HETATM") for ln in glycan)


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


def prepare_for_leap(system_dir, glycan_dir, output_dir, config):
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
        glycan_data = utils.get_system_data(glycan_dir)
        has_glycans = bool(glycan_data.get("has_glycans"))
        system_data["has_glycans"] = has_glycans

        if has_glycans:
            glycan_residues = glycan_data["glycan_residues"]
            system_data["glycan_residues"] = glycan_residues
            pdb_in = utils.get_pdb_filepath(output_dir, PDBType.GLYCAN_MERGED)
            n_atoms = merge_glycans(
                ter_pdb,
                utils.get_glycans_raw_filepath(glycan_dir),
                pdb_in,
            )
            logger.info(
                f"Merged {n_atoms} glycan atoms ({len(glycan_residues)} residues) "
                f"-> {pdb_in}",
            )
            sugar_flags = f"resmapfile {utils.find_sugar_map()}"
        else:
            logger.info("No glycans for this system")
            pdb_in = ter_pdb
            sugar_flags = "nosugars"

        run_prepareforleap(
            pdb_in,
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
    def add_arguments(self, parser):
        parser.add_argument(
            "--glycan_dir",
            help="Directory with this row's extract_glycans output.",
            required=True,
        )

    def check_required_files(self, system_dir, args):
        return utils.system_data_present(system_dir) and utils.pdb_present(
            system_dir,
            pdb_type=PDBType.WITH_TER,
        )

    def run(self, system_dir, output_dir, config, args):
        prepare_for_leap(system_dir, args.glycan_dir, output_dir, config)


if __name__ == "__main__":
    PrepareForLeap().execute()
