#!/usr/bin/env python3
"""Add the 12-6-4 C4 term for every ion to system.prmtop (OPC water only)."""

import os
import shutil
import sys

import parmed
from ensembleflow import utils
from parmed.tools import add12_6_4
from prepare_tleap import METALS_1264, ZAFF_ZN_RESNAMES

prmtop, inpcrd, mdconfig = sys.argv[1], sys.argv[2], sys.argv[3]
setup_cfg = utils.load_md_config(mdconfig)["system_setup"]

if not setup_cfg.get("ion_1264"):
    sys.exit()

if setup_cfg["water_forcefield"] != "leaprc.water.opc":
    sys.exit("ion_1264 is only set up for leaprc.water.opc")

# AMBERHOME is unset in the container; find the file next to tleap.
amber_dir = os.path.dirname(os.path.dirname(shutil.which("tleap")))
polfile = os.path.join(amber_dir, "dat", "leap", "parm", "lj_1264_pol.dat")

# ParmEd may reorder atoms (e.g. glycans), so rewrite the inpcrd too.
parm = parmed.load_file(prmtop, xyz=inpcrd)

# One-atom residues are ions, except bonded ZAFF Zn.
ions = sorted(
    {res.name for res in parm.residues if len(res.atoms) == 1} - ZAFF_ZN_RESNAMES,
)

if not METALS_1264 & set(ions):
    print("12-6-4: no metal ion in this system; keeping 12-6 ions")
    sys.exit()

add12_6_4(parm, ":" + ",".join(ions), "watermodel", "OPC", "polfile", polfile).execute()
parm.save(prmtop, overwrite=True)
parm.save(inpcrd, format="rst7", overwrite=True)
print(f"12-6-4: added C4 terms for {ions}")
