#!/usr/bin/env python3
"""Fail if a ZAFF Zn in system.prmtop is not bonded to its own 4 ligands.

Usage: check_zaff.py system.prmtop system.inpcrd

A `bond` line that points at a missing atom already stops tleap (fatal
error, non-zero exit). What tleap accepts silently is a bond to the wrong
atom that does exist - e.g. an off-by-one residue number landing on the
His or Cys next door. So for every ZAFF Zn this checks that it has exactly
4 bonds, each to a Cys SG / His ND1 / NE2 of a ZAFF-renamed residue, at
bonding distance in the built coordinates.
"""
import sys

import parmed
from prepare_tleap import ZAFF_CENTERS, ZAFF_ZN_RESNAMES

# Atoms a ZAFF Zn can be bonded to: Cys SG, His ND1 or NE2.
LIGAND_ATOMS = {"SG", "ND1", "NE2"}
# Residue names ZAFF gives the Cys and His of a site (CY1..CY5, HE1, HD1..HD3).
LIGAND_RESNAMES = {name for c in ZAFF_CENTERS.values() for name in (c[2], c[3]) if name}
# Longest Zn-ligand distance accepted (A). ZAFF bonds are 2.0-2.4 A; a bond
# to a wrong atom elsewhere in the protein is much longer.
MAX_BOND_LENGTH = 3.0

prmtop, inpcrd = sys.argv[1], sys.argv[2]
parm = parmed.load_file(prmtop, xyz=inpcrd)

zincs = [res for res in parm.residues if res.name in ZAFF_ZN_RESNAMES]
if not zincs:
    print("ZAFF: no bonded Zn in this system")
    sys.exit()

for res in zincs:
    zn = res.atoms[0]
    partners = [bond.atom2 if bond.atom1 is zn else bond.atom1 for bond in zn.bonds]
    report = []
    ok = len(partners) == 4
    for atom in partners:
        dist = ((atom.xx - zn.xx) ** 2 + (atom.xy - zn.xy) ** 2 + (atom.xz - zn.xz) ** 2) ** 0.5
        report.append(f"{atom.residue.name} {atom.residue.idx + 1}.{atom.name} {dist:.2f} A")
        if (
            atom.name not in LIGAND_ATOMS
            or atom.residue.name not in LIGAND_RESNAMES
            or dist > MAX_BOND_LENGTH
        ):
            ok = False
    if not ok:
        sys.exit(
            f"ZAFF: {res.name} {res.idx + 1} should be bonded to 4 SG/ND1/NE2 "
            f"atoms of its ZAFF residues within {MAX_BOND_LENGTH} A, but is "
            f"bonded to {len(partners)}: {report}. Check the `bond` lines in "
            "tleap_2.in.",
        )
    print(f"ZAFF: {res.name} {res.idx + 1} bonded to {', '.join(report)}")
