#!/usr/bin/env python3
# Capping geometry (create_universe/get_ace_pos/get_nme_pos) adapted from a
# script by Mohd Ibrahim, Technical University of Munich
# (ibrahim.mohd@tum.de). Builds standalone ACE/NME residues by simple
# vector-geometry placement relative to each flagged terminus

import hashlib
import logging
import shutil
import traceback
import warnings

import MDAnalysis
import numpy as np
from mdflow import utils
from mdflow.filenames import PDBType
from mdflow.step import PipelineStep

warnings.filterwarnings("ignore")

logger = logging.getLogger(__name__)


def create_universe(n_atoms, name, resname, positions, resids, segid):
    u_new = MDAnalysis.Universe.empty(
        n_atoms=n_atoms,
        n_residues=n_atoms,
        atom_resindex=np.arange(n_atoms),
        residue_segindex=np.arange(n_atoms),
        n_segments=n_atoms,
        trajectory=True,
    )  # necessary for adding coordinates

    u_new.add_TopologyAttr("name", name)
    u_new.add_TopologyAttr("resid", resids)
    u_new.add_TopologyAttr("resname", resname)
    u_new.atoms.positions = positions
    u_new.add_TopologyAttr("segid", n_atoms * [segid])
    u_new.add_TopologyAttr("chainID", n_atoms * [segid])

    return u_new


def get_nme_methyl_pos(carbon_position, oxygen_position, N_position):
    """
    Places NME's methyl carbon as a trans peptide would place the next
    residue's CA: in the O=C-N plane, C-N-C angle 120 deg, N-C 1.45 A,
    on the same side as O (omega = 180 deg). Extending the C->N line
    instead gives a linear C-N-C that PROPKA cannot protonate (it
    divides by a zero-length vector placing the amide H).
    """
    u = carbon_position - N_position
    u /= np.sqrt(sum(u**2))
    w = oxygen_position - carbon_position
    w -= np.dot(w, u) * u
    w /= np.sqrt(sum(w**2))
    angle = np.radians(120.0)
    return N_position + 1.45 * (np.cos(angle) * u + np.sin(angle) * w)


def get_nme_pos(end_residue):
    """
    Places NME's N (aligned with any OXT, or extrapolated from O/CA/C)
    and C (its methyl carbon).
    """
    index_c = np.where(end_residue.names == "C")[0][0]
    index_o = np.where(end_residue.names == "O")[0][0]
    carbon_position = end_residue.positions[index_c]
    oxygen_position = end_residue.positions[index_o]

    if "OXT" in end_residue.names:
        index = np.where(end_residue.names == "OXT")[0][0]
        N_position = end_residue.positions[index]
    else:
        # find midpoint of O and CA
        index_ca = np.where(end_residue.names == "CA")[0][0]
        mid_point = (oxygen_position + end_residue.positions[index_ca]) / 2

        # find vector connecting mid_point and C
        vector = carbon_position - mid_point
        vector /= np.sqrt(sum(vector**2))
        N_position = carbon_position + 1.36 * vector

    C_position = get_nme_methyl_pos(carbon_position, oxygen_position, N_position)

    return N_position, C_position


def get_ace_pos(end_residue):
    """Places ACE's carbonyl C, methyl C, and carbonyl O."""
    index_ca = np.where(end_residue.names == "CA")[0][0]
    index_n = np.where(end_residue.names == "N")[0][0]
    vector = end_residue.positions[index_n] - end_residue.positions[index_ca]
    vector /= np.sqrt(sum(vector**2))

    C1_position = end_residue.positions[index_n] + 1.36 * vector

    xa, ya, za = end_residue.positions[index_ca]
    xg, yg, zg = C1_position

    seed_key = f"{end_residue.chainIDs[0]}_{end_residue.resids[0]}"
    seed = int(hashlib.sha256(seed_key.encode()).hexdigest(), 16) % (2**32)
    rng = np.random.default_rng(seed)
    orientation = rng.uniform(-1, 1, size=3)
    nx, ny, nz = orientation / np.sqrt(sum(orientation**2))

    x1 = xg - (xa - xg) / 2 + np.sqrt(3) * (ny * (za - zg) - nz * (ya - yg)) / 2
    y1 = yg - (ya - yg) / 2 + np.sqrt(3) * (nz * (xa - xg) - nx * (za - zg)) / 2
    z1 = zg - (za - zg) / 2 + np.sqrt(3) * (nx * (ya - yg) - ny * (xa - xg)) / 2

    x2 = xg - (xa - xg) / 2 - np.sqrt(3) * (ny * (za - zg) - nz * (ya - yg)) / 2
    y2 = yg - (ya - yg) / 2 - np.sqrt(3) * (nz * (xa - xg) - nx * (za - zg)) / 2
    z2 = zg - (za - zg) / 2 - np.sqrt(3) * (nx * (ya - yg) - ny * (xa - xg)) / 2

    C2_position = np.array([x1, y1, z1])
    O_position = np.array([x2, y2, z2])

    vector = C2_position - C1_position
    vector /= np.sqrt(sum(vector**2))
    C2_position = C1_position + 1.36 * vector

    vector = O_position - C1_position
    vector /= np.sqrt(sum(vector**2))
    O_position = C1_position + 1.36 * vector

    return C1_position, C2_position, O_position


def build_ace_universe(end_residue, resid, segid):
    positions = np.array(get_ace_pos(end_residue))
    names = ["C", "CH3", "O"]
    return create_universe(
        n_atoms=3,
        name=names,
        resname=3 * ["ACE"],
        positions=positions,
        resids=resid * np.ones(3),
        segid=segid,
    )


def build_nme_universe(end_residue, resid, segid):
    """
    The methyl carbon is named "C", not "CH3": ff19SB loads aminoct12.lib,
    whose NME template is N, H, C, H1, H2, H3 ("CH3"/"HH3x" are the names
    in aminoct12.redq.lib, which ff19SB doesn't load). tleap's loadpdb
    matches atoms to the template by name, and neither reduce nor
    pdb4amber renames this atom - with "CH3", tleap adds its own "C" and
    then fails with "CH3 does not have a type".
    """
    positions = np.array(get_nme_pos(end_residue))
    names = ["N", "C"]
    return create_universe(
        n_atoms=2,
        name=names,
        resname=2 * ["NME"],
        positions=positions,
        resids=resid * np.ones(2),
        segid=segid,
    )


def cap_chain(chain, chain_id, cap_n_resids, cap_c_resids):
    protein_chain = chain.select_atoms(
        "resname " + " ".join(sorted(utils.PROTEIN_RESNAMES)),
    )
    non_protein_atoms = chain.select_atoms(
        "not resname " + " ".join(sorted(utils.PROTEIN_RESNAMES)),
    )
    residues = list(protein_chain.residues)

    fragments = [[]]
    for res in residues:
        if res.resid in cap_n_resids and fragments[-1]:
            fragments.append([])
        fragments[-1].append(res)
        if res.resid in cap_c_resids:
            fragments.append([])
    fragments = [f for f in fragments if f]

    pieces = []
    for frag_residues in fragments:
        first_res, last_res = frag_residues[0], frag_residues[-1]
        cap_n = first_res.resid in cap_n_resids
        cap_c = last_res.resid in cap_c_resids

        frag_atoms = frag_residues[0].atoms
        for res in frag_residues[1:]:
            frag_atoms = frag_atoms + res.atoms

        if cap_n:
            ace_uni = build_ace_universe(first_res.atoms, first_res.resid - 1, chain_id)
            pieces.append(ace_uni.atoms)

        last_res_atoms = last_res.atoms
        if cap_c and "OXT" in last_res_atoms.names:
            oxt_atom_index = last_res_atoms[
                np.where(last_res_atoms.names == "OXT")[0][0]
            ].index
            frag_atoms = frag_atoms.select_atoms(f"not index {oxt_atom_index}")
            last_res_atoms = last_res_atoms.select_atoms("not name OXT")

        pieces.append(frag_atoms)

        if cap_c:
            nme_uni = build_nme_universe(last_res_atoms, last_res.resid + 1, chain_id)
            pieces.append(nme_uni.atoms)

    if len(non_protein_atoms) > 0:
        pieces.append(non_protein_atoms)

    return MDAnalysis.Merge(*pieces).atoms


def _ter_line_for(atom_line):
    res_name = atom_line[17:20]
    chain_id = atom_line[21]
    res_seq = atom_line[22:26]
    return "TER   {serial:>5d}      " + res_name + " " + chain_id + res_seq + "\n"


def insert_ter_and_renumber(pdb_path):
    with open(pdb_path) as f:
        lines = f.readlines()

    tagged = []
    prev_atom_line = None
    prev_chain = None
    for line in lines:
        record = line[:6]
        if record == "ATOM  ":
            chain_id = line[21]
            if prev_atom_line is not None and chain_id != prev_chain:
                tagged.append(("TER", _ter_line_for(prev_atom_line)))
            prev_atom_line = line
            prev_chain = chain_id
            tagged.append(("ATOM", line))
        elif record == "HETATM":
            if prev_atom_line is not None:
                tagged.append(("TER", _ter_line_for(prev_atom_line)))
                prev_atom_line = None
                prev_chain = None
            tagged.append(("HETATM", line))
        else:
            if prev_atom_line is not None:
                tagged.append(("TER", _ter_line_for(prev_atom_line)))
                prev_atom_line = None
                prev_chain = None
            tagged.append((record.strip(), line))
    if prev_atom_line is not None:
        tagged.append(("TER", _ter_line_for(prev_atom_line)))

    out_lines = []
    serial = 1
    for kind, line in tagged:
        if kind in ("ATOM", "HETATM"):
            line = line[:6] + f"{serial:>5d}" + line[11:]
            serial += 1
        elif kind == "TER":
            line = line.format(serial=serial)
            serial += 1
        out_lines.append(line)

    with open(pdb_path, "w") as f:
        f.writelines(out_lines)


def cap_termini(system_dir, output_dir, config):
    """ """
    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    try:
        fixed_pdb_path = utils.get_pdb_filepath(system_dir, PDBType.FIXED)
        capped_pdb_path = utils.get_pdb_filepath(output_dir, PDBType.CAPPED)

        system_data = utils.get_system_data(system_dir)
        termini_to_cap = system_data.get("termini_to_cap") or []
        logger.info(f"Termini flagged for capping: {termini_to_cap}")
        if not termini_to_cap:
            logger.info(
                "No unresolved termini flagged; carrying structure forward unchanged.",
            )
            shutil.copy2(fixed_pdb_path, capped_pdb_path)
            return

        caps_by_chain = {}
        for chain_id, residue_number, terminus in termini_to_cap:
            caps_by_chain.setdefault(chain_id, {"N": set(), "C": set()})[terminus].add(
                residue_number,
            )
        u = MDAnalysis.Universe(fixed_pdb_path)

        pieces = []
        for seg in u.segments:
            chain = seg.atoms
            is_protein = any(
                name.upper() in utils.PROTEIN_RESNAMES for name in chain.residues.resnames
            )
            if is_protein and seg.segid in caps_by_chain:
                flags = caps_by_chain[seg.segid]
                logger.info(
                    f"  Capping chain {seg.segid}: "
                    f"ACE before residue(s)={sorted(flags['N'])} "
                    f"NME after residue(s)={sorted(flags['C'])}",
                )
                pieces.append(cap_chain(chain, seg.segid, flags["N"], flags["C"]))
            else:
                pieces.append(chain)

        capped = MDAnalysis.Merge(*pieces)
        if u.dimensions is not None:
            capped.dimensions = u.dimensions

        capped.atoms.write(capped_pdb_path)
        insert_ter_and_renumber(capped_pdb_path)

    except Exception as e:
        name = utils.get_system_data(system_dir)["name"]
        logger.error(f"Failed processing {name}: {e}")
        logger.error(traceback.format_exc())

    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


class CapTermini(PipelineStep):
    def check_required_files(self, system_dir, args):
        return utils.system_data_present(system_dir) and utils.pdb_present(
            system_dir,
            pdb_type=PDBType.FIXED,
        )

    def run(self, system_dir, output_dir, config, args):
        cap_termini(system_dir, output_dir, config)
        logger.info("Terminus capping complete.")


if __name__ == "__main__":
    CapTermini().execute()
