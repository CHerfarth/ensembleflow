#!/usr/bin/env python3
"""Add the 12-6-4 C4 term for every ion to system.prmtop (OPC water only)."""
import os
import shutil
import sys

import parmed
from mdflow import utils
from parmed.tools import add12_6_4
from prepare_tleap import METALS_1264, ZAFF_ZN_RESNAMES

prmtop, inpcrd, mdconfig = sys.argv[1], sys.argv[2], sys.argv[3]
setup_cfg = utils.load_md_config(mdconfig)["system_setup"]

# Switch is off -> leave the prmtop alone.
if not setup_cfg.get("ion_1264"):
    sys.exit()

# The C4 values below are the OPC ones; stop if another water model is used.
if setup_cfg["water_forcefield"] != "leaprc.water.opc":
    sys.exit("ion_1264 is only set up for leaprc.water.opc")

# AMBERHOME is empty in the container, so point ParmEd at the data file
# that sits in the same Amber install as tleap.
amber_dir = os.path.dirname(os.path.dirname(shutil.which("tleap")))
polfile = os.path.join(amber_dir, "dat", "leap", "parm", "lj_1264_pol.dat")

# Load the coordinates too: ParmEd reorders atoms when a molecule's atoms are
# not contiguous (e.g. glycans in 5UK5), so the inpcrd must be saved in the
# same order as the prmtop or the coordinates get scrambled.
parm = parmed.load_file(prmtop, xyz=inpcrd)

# Ions are the only one-atom residues: MG, CA, ZN, ... and the Na+/Cl- counterions.
# A ZAFF Zn (ZN1..ZN5) is also one atom, but it is bonded to its site, so it
# is not an ion and gets no C4 term.
ions = sorted(
    {res.name for res in parm.residues if len(res.atoms) == 1} - ZAFF_ZN_RESNAMES,
)

# No metal -> tleap kept the default 12-6 ions (see prepare_tleap.ion_1264_block),
# so there is nothing to add.
if not METALS_1264 & set(ions):
    print("12-6-4: no metal ion in this system; keeping 12-6 ions")
    sys.exit()

add12_6_4(parm, ":" + ",".join(ions), "watermodel", "OPC", "polfile", polfile).execute()
parm.save(prmtop, overwrite=True)
parm.save(inpcrd, format="rst7", overwrite=True)
print(f"12-6-4: added C4 terms for {ions}")
