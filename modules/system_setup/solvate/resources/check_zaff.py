#!/usr/bin/env python3
"""Fail if a ZAFF Zn is not bonded to 4 SG/ND1/NE2 atoms of its own site.

Usage: check_zaff.py system.prmtop system.inpcrd
"""

import sys

import parmed
from prepare_tleap import ZAFF_CENTERS, ZAFF_ZN_RESNAMES

LIGAND_ATOMS = {"SG", "ND1", "NE2"}
LIGAND_RESNAMES = {name for c in ZAFF_CENTERS.values() for name in (c[2], c[3]) if name}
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
        dist = (
            (atom.xx - zn.xx) ** 2 + (atom.xy - zn.xy) ** 2 + (atom.xz - zn.xz) ** 2
        ) ** 0.5
        report.append(
            f"{atom.residue.name} {atom.residue.idx + 1}.{atom.name} {dist:.2f} A",
        )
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
