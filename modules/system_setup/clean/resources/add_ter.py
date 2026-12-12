#!/usr/bin/env python3
"""
Writes TER records so tleap splits the structure where it should.

tleap bonds each residue's tail to the next residue's head unless a TER
separates them, and only gives the C-terminal template (with OXT) to the
residue right before a TER. A missing TER after a C-terminus is fatal
("OXT does not have a type"). cpptraj prepareforleap keeps input TERs
(its default pdbout mode is `pdbter`), so the TERs written here reach tleap.

Every existing TER is dropped and the set is rebuilt from these rules.
A TER goes after a residue when the next residue:
  - is in another chain,
  - follows a C-terminus (residue with OXT) or an NME cap,
  - crosses a polymer / non-polymer boundary (ion, water, ligand), or
  - is a polymer residue not bonded to this one (C-N > GAP_CUTOFF), i.e.
    an uncapped chain break. This is logged as a warning: fix_pdb should
    have filled or capped it.
"""

import logging
import math
import traceback

from ensembleflow import utils
from ensembleflow.filenames import PDBType
from ensembleflow.step import PipelineStep

logger = logging.getLogger(__name__)

ATOM_RECORDS = ("ATOM  ", "HETATM")
CAPS = {"ACE", "NME"}
GAP_CUTOFF = 2.0  # Angstrom, same threshold renumbering.py uses for C-N bonds


def residue_key(line):
    # resName, chainID, resSeq, iCode
    return line[17:20], line[21], line[22:26], line[26]


def group_residues(lines):
    """
    Splits PDB lines into (header, residues, footer). Each residue is a list
    of its atom lines, in file order. TER lines are dropped.
    """
    header, residues, footer = [], [], []
    current_key = None
    for line in lines:
        record = line[:6]
        if record in ATOM_RECORDS:
            if footer:
                raise ValueError(f"Atom record after END/CONECT: {line.rstrip()}")
            key = residue_key(line)
            if key != current_key:
                residues.append([])
                current_key = key
            residues[-1].append(line)
        elif record.startswith("TER"):
            current_key = None
        elif residues:
            footer.append(line)
        else:
            header.append(line)
    return header, residues, footer


def atom_names(residue):
    return {line[12:16].strip() for line in residue}


def coords(residue, name):
    for line in residue:
        if line[12:16].strip() == name:
            return float(line[30:38]), float(line[38:46]), float(line[46:54])
    return None


def is_polymer(residue):
    resname = residue[0][17:20].strip()
    return resname in CAPS or {"N", "CA", "C"} <= atom_names(residue)


def describe(residue):
    line = residue[0]
    return f"{line[17:20].strip()} {line[21]}{line[22:27].strip()}"


def ter_reason(res, nxt):
    """Why a TER goes between res and nxt, or None if they stay joined."""
    if res[0][21] != nxt[0][21]:
        return "chain change"
    if "OXT" in atom_names(res):
        return "C-terminus"
    if res[0][17:20].strip() == "NME":
        return "NME cap"
    if is_polymer(res) != is_polymer(nxt):
        return "polymer / non-polymer boundary"
    if not is_polymer(res):
        return None  # consecutive ions/waters/ligands: no head/tail, no TER needed
    if nxt[0][17:20].strip() == "ACE":
        return "ACE cap"
    c, n = coords(res, "C"), coords(nxt, "N")
    if c is None or n is None:
        return None
    distance = math.dist(c, n)
    if distance > GAP_CUTOFF:
        logger.warning(
            f"Uncapped chain break between {describe(res)} and {describe(nxt)} "
            f"(C-N {distance:.2f} A); writing TER so tleap does not bond across it",
        )
        return "chain break"
    return None


def add_ter_lines(lines):
    """Returns the PDB lines with TERs rebuilt, and the (residue, reason) list."""
    header, residues, footer = group_residues(lines)
    out = list(header)
    placed = []
    for i, res in enumerate(residues):
        out.extend(res)
        nxt = residues[i + 1] if i + 1 < len(residues) else None
        reason = "end" if nxt is None else ter_reason(res, nxt)
        if reason:
            out.append("TER\n")
            placed.append((describe(res), reason))
    out.extend(footer)
    return out, placed


def add_ter(system_dir, output_dir, config):
    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        in_path = utils.get_pdb_filepath(system_dir, PDBType.LIGAND_STRIPPED)
        out_path = utils.get_pdb_filepath(output_dir, PDBType.WITH_TER)
        with open(in_path) as f:
            lines, placed = add_ter_lines(f.readlines())
        with open(out_path, "w") as f:
            f.writelines(lines)

        logger.info(
            f"Wrote {len(placed)} TER records: "
            + ", ".join(f"{res} ({reason})" for res, reason in placed),
        )

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed processing {name}: {e}")
        logger.error(traceback.format_exc())
        raise

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


class AddTer(PipelineStep):
    def check_required_files(self, system_dir, args):
        return utils.system_data_present(system_dir) and utils.pdb_present(
            system_dir,
            pdb_type=PDBType.LIGAND_STRIPPED,
        )

    def run(self, system_dir, output_dir, config, args):
        add_ter(system_dir, output_dir, config)


if __name__ == "__main__":
    AddTer().execute()
