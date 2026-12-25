"""
cpptraj prepareforleap, run once per system by clean (glycans included;
protonate merged them back).

prepareforleap renames residues for Amber (disulfide Cys -> CYX, sugars ->
GLYCAM names), renumbers residues 1..N and writes the inter-residue bonds
tleap needs (disulfides, glycan linkages) as `bond` lines in a separate
file. Its PDB has no CONECT records, so those bond lines are the only way
the bonds reach tleap. TERs are copied from the input (default pdbter mode).
"""

import os
import subprocess

LEAP_UNIT = "protein"  # unit name in the tleap templates


def run_prepareforleap(pdb_in, pdb_out, leap_file, workdir, flags):
    """
    Runs prepareforleap on pdb_in, writing pdb_out and the tleap bond lines
    to leap_file. `flags` are the extra prepareforleap keywords. The cpptraj
    input and log are written to workdir.
    """
    cpptraj_in = os.path.join(workdir, "prepareforleap.in")
    cpptraj_log = os.path.join(workdir, "prepareforleap.log")
    with open(cpptraj_in, "w") as f:
        f.write(
            f"parm {pdb_in}\n"
            f"loadcrd {pdb_in} name In\n"
            f"prepareforleap crdset In name Final pdbout {pdb_out} "
            f"out {leap_file} leapunitname {LEAP_UNIT} {flags}\n"
            "run\n"
            "quit\n",
        )
    with open(cpptraj_log, "w") as log:
        result = subprocess.run(
            ["cpptraj", "-i", cpptraj_in],
            stdout=log,
            stderr=subprocess.STDOUT,
        )
    if result.returncode != 0 or not os.path.isfile(pdb_out):
        raise RuntimeError(
            f"cpptraj prepareforleap failed (exit {result.returncode}); "
            f"see {cpptraj_log}",
        )


def read_bond_lines(leap_file):
    with open(leap_file) as f:
        return [ln.strip() for ln in f if ln.startswith("bond ")]


def is_disulfide(bond_line):
    _, a, b = bond_line.split()
    return a.endswith(".SG") and b.endswith(".SG")
