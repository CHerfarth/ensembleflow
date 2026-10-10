#!/usr/bin/env python3
"""
Caches antechamber/parmchk2's output (GAFF2 atom types, AM1-BCC charges,
and the derived .frcmod) by ligand chemical identity, so the same cofactor
(e.g. GTP) showing up in many complexes only gets AM1-BCC-parameterized
once instead of once per complex.

What's cached and why it's safe to reuse: a ligand's charges/atom types
and its .frcmod depend only on its chemical graph (heavy atoms, bonds,
protonation state) - not on which protein it's bound to or where it sits
in that protein's binding site. The .frcmod in particular is purely a
function of GAFF2 atom-type *combinations* (bond/angle/dihedral/nonbon
parameters), so it's identical for any two instances of the same molecule
regardless of geometry.

What's NOT cached, deliberately: each system's own 3D coordinates. A
cache hit builds this system's mol2 from ITS OWN extracted+protonated
ligand (real crystallographic pose), only borrowing the cached
charge/type per atom by name - never another system's geometry. See
parameterize_ligand.py for where the two get combined, and
protonate_ligand.py for why an .sdf (bond orders) is written alongside
the .pdb (coordinates) - a cache hit never invokes antechamber, so it
never gets antechamber's own from-geometry bond perception either, and
needs those bonds from somewhere reliable instead.
"""

import hashlib
import json
import os
import shutil

import MDAnalysis
from rdkit import Chem


def cache_key(resname, chosen_smiles, charge_method, atom_type, net_charge):
    raw = f"{resname}|{chosen_smiles}|{charge_method}|{atom_type}|{net_charge}"
    return hashlib.sha256(raw.encode()).hexdigest()[:16]


def _entry_dir(cache_dir, key):
    return os.path.join(cache_dir, key)


def load_entry(cache_dir, key):
    """
    Returns (atom_params, frcmod_path) for a complete cache entry, or
    (None, None) if none exists yet. atom_params maps atom name ->
    {"type": ..., "charge": ...}.

    Both files are required to count as a hit (not just the entry
    directory's existence) - a writer that's only partway through
    store_entry() below is never mistaken for a hit; a reader that loses
    that race just sees a miss and recomputes, which is safe, only
    occasionally redundant.
    """
    entry_dir = _entry_dir(cache_dir, key)
    meta_path = os.path.join(entry_dir, "atom_params.json")
    frcmod_path = os.path.join(entry_dir, "params.frcmod")
    if not (os.path.isfile(meta_path) and os.path.isfile(frcmod_path)):
        return None, None
    with open(meta_path) as f:
        atom_params = json.load(f)["atom_params"]
    return atom_params, frcmod_path


def store_entry(cache_dir, key, atom_params, frcmod_src_path):
    """
    Writes a cache entry. Each file is written to a pid-suffixed temp
    path and then atomically renamed into place (os.replace) - several
    parallel systems racing on the same cache-miss key can all write
    concurrently without ever exposing a half-written file to a reader;
    whichever writer finishes last simply wins, which is fine since they
    all compute the same result for the same key.
    """
    entry_dir = _entry_dir(cache_dir, key)
    os.makedirs(entry_dir, exist_ok=True)

    tmp_meta = os.path.join(entry_dir, f".atom_params.{os.getpid()}.tmp")
    with open(tmp_meta, "w") as f:
        json.dump({"atom_params": atom_params}, f)
    os.replace(tmp_meta, os.path.join(entry_dir, "atom_params.json"))

    tmp_frcmod = os.path.join(entry_dir, f".params.{os.getpid()}.tmp")
    shutil.copy2(frcmod_src_path, tmp_frcmod)
    os.replace(tmp_frcmod, os.path.join(entry_dir, "params.frcmod"))


def parse_mol2_atom_params(mol2_path):
    """
    Reads an antechamber-produced mol2's per-atom GAFF2 type and AM1-BCC
    charge into {atom_name: {"type": ..., "charge": ...}}, ready for
    store_entry().
    """
    u = MDAnalysis.Universe(mol2_path, format="MOL2")
    return {
        atom.name: {"type": atom.type, "charge": float(atom.charge)} for atom in u.atoms
    }


def build_mol2_from_cache(sdf_path, pdb_path, resname, atom_params, mol2_out_path):
    """
    Builds a mol2 for THIS system's own ligand instance - real
    coordinates and atom names from pdb_path, real bonds from sdf_path -
    using cached GAFF2 types/AM1-BCC charges looked up by atom name.
    sdf_path and pdb_path must have been written from the same RDKit mol
    in the same atom order (protonate_ligand.py writes both from one
    `mol` object, so this holds by construction); this function never
    reorders either one, so that correspondence is preserved.

    Raises KeyError if any atom name in this system's ligand isn't
    covered by atom_params, rather than silently writing a partially-
    parameterized mol2 - the caller treats that as a cache miss and
    falls back to running antechamber fresh, since it means this
    system's ligand doesn't match the cached entry's atom naming closely
    enough to trust.
    """
    bond_mol = Chem.MolFromMolFile(sdf_path, removeHs=False, sanitize=True)
    if bond_mol is None:
        raise ValueError(f"RDKit could not parse {sdf_path}")

    pdb_mol = Chem.MolFromPDBFile(pdb_path, removeHs=False, sanitize=False)
    if pdb_mol is None:
        raise ValueError(f"RDKit could not parse {pdb_path}")
    if pdb_mol.GetNumAtoms() != bond_mol.GetNumAtoms():
        raise ValueError(
            f"{pdb_path} ({pdb_mol.GetNumAtoms()} atoms) does not match "
            f"{sdf_path} ({bond_mol.GetNumAtoms()} atoms) atom-for-atom - "
            "can't transfer cached bonds onto it.",
        )

    names = []
    for atom in pdb_mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        names.append(info.GetName().strip() if info is not None else "")

    missing = sorted({n for n in names if n not in atom_params})
    if missing:
        raise KeyError(
            f"{len(missing)} atom name(s) in this system's ligand aren't "
            f"covered by the cached parameters: {missing[:5]}"
            f"{'...' if len(missing) > 5 else ''}",
        )

    conf = pdb_mol.GetConformer()
    positions = [conf.GetAtomPosition(i) for i in range(pdb_mol.GetNumAtoms())]
    types = [atom_params[n]["type"] for n in names]
    charges = [atom_params[n]["charge"] for n in names]

    _RDKIT_BOND_TYPE_TO_MOL2 = {
        Chem.BondType.SINGLE: "1",
        Chem.BondType.DOUBLE: "2",
        Chem.BondType.TRIPLE: "3",
        Chem.BondType.AROMATIC: "ar",
    }
    bonds = [
        (
            b.GetBeginAtomIdx() + 1,
            b.GetEndAtomIdx() + 1,
            _RDKIT_BOND_TYPE_TO_MOL2.get(b.GetBondType(), "1"),
        )
        for b in bond_mol.GetBonds()
    ]

    # Hand-written rather than built via an MDAnalysis Universe + its MOL2
    # writer: that writer only round-trips a universe already read from a
    # MOL2 file (it recycles the original file's @<TRIPOS>MOLECULE header
    # verbatim - MOL2Writer cannot currently write non MOL2 data, one
    # manually built as ours is here, raises NotImplementedError). The
    # TRIPOS MOL2 format is simple and stable, so writing it directly
    # avoids that constraint entirely; correctness is checked by reading
    # this file back with MDAnalysis's MOL2 *reader* (a separate, mature
    # code path already used by parse_mol2_atom_params above).
    lines = [
        "@<TRIPOS>MOLECULE\n",
        f"{resname[:3]}\n",
        f"{len(names):>5}{len(bonds):>5}    1    0    0\n",
        "SMALL\n",
        "USER_CHARGES\n",
        "\n",
        "@<TRIPOS>ATOM\n",
    ]
    for i, (name, pos, atype, charge) in enumerate(
        zip(names, positions, types, charges),
        start=1,
    ):
        lines.append(
            f"{i:>7} {name:<8} {pos.x:>10.4f} {pos.y:>10.4f} {pos.z:>10.4f} "
            f"{atype:<8} {1:>4} {resname[:3]:<8} {charge:>10.6f}\n",
        )
    lines.append("@<TRIPOS>BOND\n")
    for i, (a1, a2, order) in enumerate(bonds, start=1):
        lines.append(f"{i:>6}{a1:>5}{a2:>5} {order:>2}\n")

    with open(mol2_out_path, "w") as f:
        f.writelines(lines)
