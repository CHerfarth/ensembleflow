#!/usr/bin/env python3
"""
Puts the extracted glycans back next to the cleaned protein and runs
cpptraj's prepareforleap on the result, after clean and before solvate.

Why here: prepareforleap writes tleap `bond` lines using the residue
numbers of its own output PDB, so it has to run on the final structure,
after pdb4amber's renumbering. It finds each glycan linkage from geometry
(sugar C1 within bonding distance of Asn ND2 / Ser OG / Thr OG1 / another
sugar's O), which works because no protein-track step moves heavy atoms
(FastRelax off).

This is also where every non-peptide bond becomes an explicit tleap `bond`
line, disulfides included:
  - pdb4amber has already renamed disulfide cysteines to CYX and recorded
    the S-S pairs only as CONECT records. prepareforleap's output PDB drops
    CONECT, so `existingdisulfides cysmask :CYX@SG` is needed to turn them
    into bond lines (its default mask, :CYS@SG, matches nothing after the
    rename and the S-S bonds would be silently lost).
  - glycan linkages are written as bond lines by default.

The bond lines are stored in system_data["glycan_bond_lines"] (the pkl is
carried through both tleap stages; loose files aren't), and the
GLYCAM-named PDB is written as PDBType.GLYCAM. prepare_tleap.py loads that
PDB instead of 05_pdb4amber.pdb and applies the bond lines.

Systems without glycans pass through unchanged.
"""

import logging
import os
import subprocess
import traceback

from mdflow import utils
from mdflow.filenames import PDBType
from mdflow.step import PipelineStep

logger = logging.getLogger(__name__)

LEAP_UNIT = "protein"  # must match the unit name in the tleap templates


def merge_glycans(protein_pdb_path, glycans_pdb_path, out_path):
    """
    Writes the protein followed by the glycan atoms (original coordinates)
    to out_path. The glycans go before the protein's CONECT records, with
    atom serials continuing after the last protein atom, so pdb4amber's
    disulfide CONECT records still point at the right atoms.
    Returns the number of glycan atoms merged.
    """
    with open(protein_pdb_path) as f:
        protein = f.read().splitlines()
    body = [l for l in protein if not l.startswith(("CONECT", "END"))]
    conect = [l for l in protein if l.startswith("CONECT")]
    serial = max(int(l[6:11]) for l in body if l.startswith(("ATOM", "HETATM")))

    glycan = []
    with open(glycans_pdb_path) as f:
        for line in f.read().splitlines():
            if line.startswith("HETATM"):
                serial += 1
                glycan.append(line[:6] + f"{serial:5d}" + line[11:])
            elif line.startswith("TER"):
                glycan.append("TER")

    with open(out_path, "w") as f:
        f.write("\n".join(body + glycan + conect + ["END"]) + "\n")
    return sum(l.startswith("HETATM") for l in glycan)


def run_prepareforleap(merged_pdb, glycam_pdb, leap_file, problems_file, sugar_map, workdir):
    cpptraj_in = os.path.join(workdir, "prepareforleap.in")
    cpptraj_log = os.path.join(workdir, "prepareforleap.log")
    with open(cpptraj_in, "w") as f:
        f.write(
            f"parm {merged_pdb}\n"
            f"loadcrd {merged_pdb} name In\n"
            f"prepareforleap crdset In name Final pdbout {glycam_pdb} "
            f"out {leap_file} leapunitname {LEAP_UNIT} "
            "noh nohisdetect existingdisulfides cysmask :CYX@SG "
            f"keepaltloc highestocc resmapfile {sugar_map} "
            f"problemout {problems_file}\n"
            "run\n"
            "quit\n",
        )
    with open(cpptraj_log, "w") as log:
        result = subprocess.run(
            ["cpptraj", "-i", cpptraj_in],
            stdout=log,
            stderr=subprocess.STDOUT,
        )
    if result.returncode != 0 or not os.path.isfile(glycam_pdb):
        raise RuntimeError(
            f"cpptraj prepareforleap failed (exit {result.returncode}); see {cpptraj_log}",
        )


def read_bond_lines(leap_file):
    with open(leap_file) as f:
        return [l.strip() for l in f if l.startswith("bond ")]


def is_disulfide(bond_line):
    _, a, b = bond_line.split()
    return a.endswith(".SG") and b.endswith(".SG")


def count_sslink_pairs(system_dir):
    """S-S pairs pdb4amber found (one per line in its _sslink file)."""
    path = utils.get_pdb_filepath(system_dir, PDBType.PDB4AMBER)[: -len(".pdb")] + "_sslink"
    if not os.path.isfile(path):
        return 0
    with open(path) as f:
        return sum(1 for line in f if line.strip())


def prepare_glycans(system_dir, glycan_dir, output_dir, config):
    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        system_data = utils.get_system_data(system_dir)
        glycan_data = utils.get_system_data(glycan_dir)

        if not glycan_data.get("has_glycans"):
            logger.info("No glycans for this system; nothing to prepare.")
            system_data["has_glycans"] = False
            utils.dump_system_data(output_dir, system_data)
            return

        # Record that glycans are expected before doing anything that can
        # fail: prepare_tleap.py refuses to build a has_glycans system
        # without bond lines, instead of silently dropping the glycans.
        glycan_residues = glycan_data["glycan_residues"]
        system_data["has_glycans"] = True
        system_data["glycan_residues"] = glycan_residues
        utils.dump_system_data(output_dir, system_data)

        merged_pdb = utils.get_pdb_filepath(output_dir, PDBType.GLYCAN_MERGED)
        n_atoms = merge_glycans(
            utils.get_pdb_filepath(system_dir, PDBType.PDB4AMBER),
            utils.get_glycans_raw_filepath(glycan_dir),
            merged_pdb,
        )
        logger.info(
            f"Merged {n_atoms} glycan atoms ({len(glycan_residues)} residues) "
            f"into the cleaned protein -> {merged_pdb}",
        )

        glycam_pdb = utils.get_pdb_filepath(output_dir, PDBType.GLYCAM)
        leap_file = os.path.join(output_dir, "glycan_bonds.leap")
        problems_file = os.path.join(output_dir, "prepareforleap_problems.txt")
        run_prepareforleap(
            merged_pdb,
            glycam_pdb,
            leap_file,
            problems_file,
            utils.find_sugar_map(),
            output_dir,
        )

        if os.path.isfile(problems_file) and os.path.getsize(problems_file) > 0:
            with open(problems_file) as f:
                for line in f:
                    logger.warning(f"  prepareforleap: {line.rstrip()}")

        bond_lines = read_bond_lines(leap_file)
        ss_lines = [b for b in bond_lines if is_disulfide(b)]
        glycan_lines = [b for b in bond_lines if not is_disulfide(b)]

        # Every S-S pair pdb4amber found must come back as a bond line.
        expected_ss = count_sslink_pairs(system_dir)
        if len(ss_lines) != expected_ss:
            raise ValueError(
                f"pdb4amber found {expected_ss} disulfide(s) but prepareforleap "
                f"wrote {len(ss_lines)} S-S bond line(s); the missing ones "
                "would be absent from the topology.",
            )

        # Every sugar is linked through its anomeric C1 (to the protein or
        # to another sugar), so each needs one C1 bond line.
        n_c1 = sum(".C1" in b for b in glycan_lines)
        if n_c1 < len(glycan_residues):
            raise ValueError(
                f"{len(glycan_residues)} glycan residue(s) but only {n_c1} "
                "linkage(s) through C1 were found - a sugar is unlinked or "
                "too far from its partner atom (did the protein move?).",
            )

        logger.info(
            f"prepareforleap: {len(ss_lines)} S-S bond(s) (pdb4amber found "
            f"{expected_ss}), {len(glycan_lines)} glycan linkage(s)",
        )
        for b in glycan_lines:
            logger.info(f"  {b}")

        system_data["glycan_bond_lines"] = bond_lines
        utils.dump_system_data(output_dir, system_data)

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed preparing glycans for {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


class PrepareGlycans(PipelineStep):
    def add_arguments(self, parser):
        parser.add_argument(
            "--glycan_dir",
            help="Directory with this row's extract_glycans output.",
            required=True,
        )

    def run(self, system_dir, output_dir, config, args):
        prepare_glycans(system_dir, args.glycan_dir, output_dir, config)
        logger.info("Glycan preparation complete.")


if __name__ == "__main__":
    PrepareGlycans().execute()
