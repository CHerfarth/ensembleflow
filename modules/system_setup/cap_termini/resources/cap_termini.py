#!/usr/bin/env python3
# Capping geometry (create_universe/get_ace_pos/get_nme_pos) adapted from a
# script by Mohd Ibrahim, Technical University of Munich
# (ibrahim.mohd@tum.de). Builds standalone ACE/NME residues by simple
# vector-geometry placement relative to each flagged terminus

import logging
import shutil
import traceback
import warnings

import MDAnalysis
from MDAnalysis.lib.distances import distance_array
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
    # MDAnalysis.Merge keeps only the attributes every piece has; without
    # icodes on the caps, every insertion code in the structure is dropped
    # (1YYL L95/95A/95B all became L95).
    u_new.add_TopologyAttr("icodes", n_atoms * [""])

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


def place_atom(a, b, c, bond, angle_deg, torsion_deg):
    """
    Returns the position d with |c-d| = bond, angle b-c-d = angle_deg and
    dihedral a-b-c-d = torsion_deg (standard NeRF internal-coordinate
    placement).
    """
    bc = c - b
    bc /= np.linalg.norm(bc)
    n = np.cross(b - a, bc)
    n /= np.linalg.norm(n)
    m = np.cross(n, bc)
    angle, torsion = np.radians(angle_deg), np.radians(torsion_deg)
    return c + bond * (
        -np.cos(angle) * bc
        + np.sin(angle) * np.cos(torsion) * m
        + np.sin(angle) * np.sin(torsion) * n
    )


# ff19SB/ff14SB equilibrium values for the backbone peptide unit
# (C-N, C=O, C-CT bond lengths; CA-N-C, N-C-O, N-C-CT angles).
PEPTIDE_CN, PEPTIDE_CO, PEPTIDE_CCT = 1.335, 1.229, 1.522
ANGLE_CA_N_C, ANGLE_N_C_O, ANGLE_N_C_CT = 121.9, 122.9, 116.6
# Preferred phi for the capped residue when several are clash-free.
DEFAULT_PHI = -65.0
CLASH_FREE = 3.0


def ace_from_carbon(c_pos, n_pos, ca_pos):
    """O and CH3 for an ACE whose carbonyl C is at c_pos: a planar trans
    peptide, so CH3 is trans to the residue's CA (omega = 180) and O cis."""
    o_pos = place_atom(ca_pos, n_pos, c_pos, PEPTIDE_CO, ANGLE_N_C_O, 0.0)
    ch3_pos = place_atom(ca_pos, n_pos, c_pos, PEPTIDE_CCT, ANGLE_N_C_CT, 180.0)
    return o_pos, ch3_pos


def get_ace_pos(end_residue, env_positions=None):
    """
    Places ACE's carbonyl C, methyl C, and carbonyl O as a proper trans
    peptide bonded to the residue's N.

    Proline: its N already has CA and CD, so the C goes in their plane,
    opposite their bisector (planar trigonal N); phi is fixed by the ring.

    Other residues: the only free parameter is phi (C(ACE)-N-CA-C).
    It is scanned in 10 degree steps and scored by the closest distance
    from the new atoms to env_positions (every other atom in the
    structure). The phi nearest DEFAULT_PHI among clash-free choices
    (>= CLASH_FREE A) wins; if none is clash-free, the least clashing one.
    """
    names = list(end_residue.names)
    pos = {name: end_residue.positions[names.index(name)] for name in names}
    n_pos, ca_pos = pos["N"], pos["CA"]

    if end_residue.resnames[0].upper() == "PRO" and "CD" in pos:
        # In the CD-CA-N plane, opposite CD, with an ideal CA-N-C angle.
        # Deliberately not the CA/CD bisector: a ring PDBFixer rebuilt can
        # be badly off (1YCS B PRO327: N-CD 1.89 A, CA-N-CD 77 deg), and
        # the bisector would carry that error into the cap.
        c_pos = place_atom(pos["CD"], ca_pos, n_pos, PEPTIDE_CN, ANGLE_CA_N_C, 180.0)
        o_pos, ch3_pos = ace_from_carbon(c_pos, n_pos, ca_pos)
        return c_pos, ch3_pos, o_pos

    env = np.zeros((0, 3)) if env_positions is None else np.asarray(env_positions)
    own = end_residue.positions
    # Drop the residue's own atoms from the environment; they are scored
    # separately below, skipping N and CA, which are bonded/angle partners.
    if len(env):
        is_own = np.min(np.linalg.norm(env[:, None] - own[None], axis=2), axis=1) < 1e-3
        env = env[~is_own]
    own_far = np.array([p for name, p in pos.items() if name not in ("N", "CA")])

    candidates = []
    for phi in np.arange(-180.0, 180.0, 10.0):
        c_pos = place_atom(pos["C"], ca_pos, n_pos, PEPTIDE_CN, ANGLE_CA_N_C, phi)
        o_pos, ch3_pos = ace_from_carbon(c_pos, n_pos, ca_pos)
        new = np.array([o_pos, ch3_pos])
        score = np.inf
        if len(env):
            score = np.linalg.norm(env[:, None] - np.vstack([new, c_pos])[None], axis=2).min()
        if len(own_far):
            score = min(score, np.linalg.norm(own_far[:, None] - new[None], axis=2).min())
        candidates.append((score, phi, (c_pos, ch3_pos, o_pos)))

    best = max(score for score, _, _ in candidates)
    threshold = min(best, CLASH_FREE)
    ok = [c for c in candidates if c[0] >= threshold]
    _, _, chosen = min(ok, key=lambda c: abs((c[1] - DEFAULT_PHI + 180) % 360 - 180))
    return chosen


def build_ace_universe(end_residue, resid, segid, env_positions=None):
    positions = np.array(get_ace_pos(end_residue, env_positions))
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


def cap_chain(chain, chain_id, cap_n_resids, cap_c_resids, env_positions=None):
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
            ace_uni = build_ace_universe(
                first_res.atoms,
                first_res.resid - 1,
                chain_id,
                env_positions,
            )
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


WATER_RESNAMES = "HOH WAT"
WATER_CLASH = 2.5


def remove_clashing_waters(atoms):
    """
    Drops crystal waters with any atom within WATER_CLASH A of an ACE/NME
    cap atom. Such a water usually H-bonded to the charged terminus (or sat
    where the missing residue would be); left in, tleap keeps it and the
    overlap blows up minimization.
    """
    caps = atoms.select_atoms("resname ACE NME")
    waters = atoms.select_atoms(f"resname {WATER_RESNAMES}")
    if len(caps) == 0 or len(waters) == 0:
        return atoms
    dist = distance_array(waters.positions, caps.positions)
    clashing = waters[np.any(dist < WATER_CLASH, axis=1)].residues
    if len(clashing) == 0:
        return atoms
    logger.info(
        f"  Removing {len(clashing)} crystal water(s) within {WATER_CLASH} A "
        "of a new cap: "
        + ", ".join(f"{r.segid}:{r.resname}{r.resid}" for r in clashing),
    )
    return atoms - clashing.atoms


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
        # Crystal waters don't steer ACE placement: the ones in the way were
        # H-bonded to the free terminus the cap replaces, and are removed
        # below by remove_clashing_waters instead.
        env_positions = u.select_atoms(f"not resname {WATER_RESNAMES}").positions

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
                pieces.append(
                    cap_chain(
                        chain,
                        seg.segid,
                        flags["N"],
                        flags["C"],
                        env_positions,
                    ),
                )
            else:
                pieces.append(chain)

        capped = MDAnalysis.Merge(*pieces)
        if u.dimensions is not None:
            capped.dimensions = u.dimensions

        kept = remove_clashing_waters(capped.atoms)
        kept.write(capped_pdb_path)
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
