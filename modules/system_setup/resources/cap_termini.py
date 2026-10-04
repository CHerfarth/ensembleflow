#!/usr/bin/env python3
# Capping geometry (create_universe/get_ace_pos/get_nme_pos) adapted from a
# script by Mohd Ibrahim, Technical University of Munich
# (ibrahim.mohd@tum.de). Builds standalone ACE/NME residues by simple
# vector-geometry placement relative to each flagged terminus, using
# AMBER's own atom names - unlike PyRosetta's variant-patch capping (the
# previous approach here), these are genuine separate ACE/NME PDB residues
# tleap's own force field templates recognize directly.
import argparse
import hashlib
import logging
import os
import shutil
import sys
import traceback
import warnings

import MDAnalysis as mda
import numpy as np
from mdflow import utils
from mdflow.filenames import PDBType

warnings.filterwarnings("ignore")

logger = logging.getLogger(__name__)


def create_universe(n_atoms, name, resname, positions, resids, segid):
    u_new = mda.Universe.empty(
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


def get_nme_pos(end_residue):
    """Places NME's N (aligned with any OXT, or extrapolated from O/CA/C) and C (its methyl carbon)."""
    if "OXT" in end_residue.names:
        index = np.where(end_residue.names == "OXT")[0][0]
        N_position = end_residue.positions[index]
        index_c = np.where(end_residue.names == "C")[0][0]
        carbon_position = end_residue.positions[index_c]
        vector = N_position - carbon_position
        vector /= np.sqrt(sum(vector**2))

        C_position = N_position + vector * 1.36

        return N_position, C_position

    # find midpoint of O and CA
    index_o = np.where(end_residue.names == "O")[0][0]
    index_ca = np.where(end_residue.names == "CA")[0][0]

    mid_point = (end_residue.positions[index_o] + end_residue.positions[index_ca]) / 2

    # find vector connecting mid_point and C
    index_c = np.where(end_residue.names == "C")[0][0]
    vector = end_residue.positions[index_c] - mid_point
    vector /= np.sqrt(sum(vector**2))
    N_position = end_residue.positions[index_c] + 1.36 * vector
    C_position = N_position + 1.36 * vector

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

    # arbitrary unit vector: creates an arbitrary orientation for the ACE
    # residue's O/methyl plane. The orientation doesn't matter chemically -
    # it gets relaxed/minimized downstream - only the carbonyl position
    # (C1) and bond lengths matter at this stage. Seeded from the residue's
    # own chain/resid (not left to global RNG state) so the same input
    # always produces byte-identical output - otherwise every re-run of
    # this step (including ones forced by an unrelated upstream cache
    # invalidation) silently perturbs the capped geometry, which then
    # cascades into a changed content hash for every downstream Nextflow
    # task even when nothing meaningful changed.
    seed_key = f"{end_residue.chainIDs[0]}_{end_residue.resids[0]}"
    seed = int(hashlib.sha256(seed_key.encode()).hexdigest(), 16) % (2**32)
    rng = np.random.default_rng(seed)
    orientation = rng.uniform(-1, 1, size=3)
    nx, ny, nz = orientation / np.sqrt(sum(orientation**2))

    # The carbon and oxygen are placed on the vertices of an equilateral
    # triangle with another vertex as the Nitrogen atom and the C as the
    # centroid. The plane of the triangle uses the arbitrary orientation
    # above.
    x1 = xg - (xa - xg) / 2 + np.sqrt(3) * (ny * (za - zg) - nz * (ya - yg)) / 2
    y1 = yg - (ya - yg) / 2 + np.sqrt(3) * (nz * (xa - xg) - nx * (za - zg)) / 2
    z1 = zg - (za - zg) / 2 + np.sqrt(3) * (nx * (ya - yg) - ny * (xa - xg)) / 2

    x2 = xg - (xa - xg) / 2 - np.sqrt(3) * (ny * (za - zg) - nz * (ya - yg)) / 2
    y2 = yg - (ya - yg) / 2 - np.sqrt(3) * (nz * (xa - xg) - nx * (za - zg)) / 2
    z2 = zg - (za - zg) / 2 - np.sqrt(3) * (nx * (ya - yg) - ny * (xa - xg)) / 2

    C2_position = np.array([x1, y1, z1])
    O_position = np.array([x2, y2, z2])

    # rescale to a proper bond distance from C1 (the triangle construction
    # above only gives the right angles, not the right distances)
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
    positions = np.array(get_nme_pos(end_residue))
    # AMBER's ff19SB/ff14SB NME template names this atom "C" (bonded to
    # H1/H2/H3), not "CH3" - verified against protein.ff19SB.xml (AmberTools
    # 24.8, the version pinned in envs/env.yml). ACE's own methyl carbon
    # really is "CH3" (bonded to the *other* "C", the carbonyl carbon) - the
    # two residues don't share a naming convention. tleap's loadpdb matches a
    # residue's atoms to its template by name; "CH3" here matches no atom in
    # NME, and rather than error tleap silently concludes NME isn't a valid
    # continuation of the chain, silently leaving it uncapped.
    names = ["N", "CH3"]
    return create_universe(
        n_atoms=2,
        name=names,
        resname=2 * ["NME"],
        positions=positions,
        resids=resid * np.ones(2),
        segid=segid,
    )


def cap_chain(chain, chain_id, cap_n_resids, cap_c_resids):
    """
    Returns the AtomGroup for one chain with ACE/NME added at whichever
    ends are flagged, original PDB numbering preserved for the chain's own
    residues - only the two new cap residues get fresh numbers
    (first_resid - 1 for ACE, last_resid + 1 for NME).

    Returns the AtomGroup for one chain with ACE/NME added at every
    fragment boundary flagged in cap_n_resids/cap_c_resids (sets of
    residue numbers, in this chain's current PDB numbering) - not just
    the chain's overall first/last residue. A chain with one or more
    internal breaks (see utils.internal_chain_breaks, and how fix_pdb.py
    folds those into the same cap_n_ids/cap_c_ids as real termini) ends
    up as multiple contiguous fragments here, each independently capped
    at whichever of its own two ends was flagged; a chain with no
    internal breaks behaves exactly as before - one fragment, capped only
    at its real first/last residue if flagged. Original PDB numbering is
    preserved for the chain's own residues - only the new cap residues
    get fresh numbers (first_resid - 1 for ACE, last_resid + 1 for NME),
    scoped to each fragment's own first/last residue.

        Fragments are built by walking protein_chain's residues in file
    order (not sorted by number - a numbering convention can be
    non-monotonic, e.g. an insertion-coded residue) and starting a new
    fragment at any residue flagged in cap_n_resids, ending the current
    one right after any residue flagged in cap_c_resids.

    Terminus position and cap-placement geometry come from each
    fragment's own boundary Residue object directly, not re-selected
    from the universe by a resid string - PDBFixer's residue.id is the
    bare number with insertion code stored separately (see
    chain_seqres_span), so two residues sharing one bare number could
    otherwise ambiguously match the same resid-based selection.

    Restricting to STANDARD_AA resnames up front, and carrying any
    non-protein atoms sharing this chain's segment through unmodified as
    their own trailing piece, mirrors the same reasoning as before:
    PDBFixer doesn't reliably split a chain-ID-sharing ion/HETATM/water
    block into its own MDAnalysis segment (see the comment in
    cap_termini() below), and naively including those in a fragment's
    terminus math can land on a water molecule instead of the real
    protein terminus (no CA atom - crashes get_nme_pos).
    """
    protein_chain = chain.select_atoms(
        "resname " + " ".join(sorted(utils.STANDARD_AA)),
    )
    non_protein_atoms = chain.select_atoms(
        "not resname " + " ".join(sorted(utils.STANDARD_AA)),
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

        # Plain AtomGroup concatenation (not mda.Merge) - stays a view
        # into the original universe, so last_res's atom .index values
        # (used below for OXT removal) stay valid against it.
        frag_atoms = frag_residues[0].atoms
        for res in frag_residues[1:]:
            frag_atoms = frag_atoms + res.atoms

        if cap_n:
            ace_uni = build_ace_universe(first_res.atoms, first_res.resid - 1, chain_id)
            pieces.append(ace_uni.atoms)

        last_res_atoms = last_res.atoms
        if cap_c and "OXT" in last_res_atoms.names:
            # fix_pdb.py only suppresses PDBFixer's automatic OXT-completion
            # for a flagged residue - it can't remove an OXT that was already
            # present in the deposited structure, since that atom was never
            # "missing" and so was never in missingTerminals to begin with.
            # That's the expected case here, not a rare one: crystallographers
            # commonly model a complete carboxylate on whatever residue is
            # last visible in the density, independent of whether it's the
            # real biological terminus - exactly the kind of residue this
            # pipeline flags for capping (e.g. a construct boundary). A
            # residue can't have both a full carboxylate and an NME cap, so
            # drop it defensively if present.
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

    return mda.Merge(*pieces).atoms


def _ter_line_for(atom_line):
    res_name = atom_line[17:20]
    chain_id = atom_line[21]
    res_seq = atom_line[22:26]
    return "TER   {serial:>5d}      " + res_name + " " + chain_id + res_seq + "\n"


def insert_ter_and_renumber(pdb_path):
    """
    MDAnalysis's PDBWriter never writes TER records (verified against its
    format table - there's no 'TER' entry at all), but tleap relies on TER
    to know where one chain ends and another begins. Inserts one after the
    last ATOM line of each contiguous same-chain run, and before/after
    each HETATM entity, matching standard PDB convention - then renumbers
    every ATOM/HETATM/TER serial sequentially, since inserting lines
    invalidates MDAnalysis's original numbering.
    """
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

        # The decision (comparing each chain's first/last present residue
        # against SEQRES's first/last entry, plus any internal break
        # found - see utils.internal_chain_breaks) is made once, in
        # fix_pdb.py - before addMissingAtoms(), since that's also where
        # automatic OXT-completion has to be suppressed for whatever gets
        # flagged here. This step just applies the recorded decision, it
        # doesn't re-derive it. A chain can have more than one entry per
        # terminus type now (one real terminus plus one side of each
        # internal break), so these accumulate into sets of residue
        # numbers rather than a single bool per terminus.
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
        u = mda.Universe(fixed_pdb_path)

        pieces = []
        for seg in u.segments:
            # A PDB chain letter isn't unique to one MDAnalysis Segment -
            # MDAnalysis starts a new segment at each TER record, same as
            # OpenMM does for Topology.Chain, so a solvent block deposited
            # under the same one-letter ID as its adjacent polymer (e.g.
            # 2OOB's waters numbered under chain "A"/"B", after those
            # chains' own protein residues) is a *different* segment object
            # that happens to share the same .segid string. Use each
            # segment's own .atoms (not u.select_atoms(f"segid {segid}"),
            # which searches the whole universe by string and would merge
            # this segment back together with any other same-lettered one)
            # and only treat it as a chain to cap if it's actually protein.
            chain = seg.atoms
            is_protein = any(
                name.upper() in utils.STANDARD_AA for name in chain.residues.resnames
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

        capped = mda.Merge(*pieces)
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


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--system_dir",
        help="Directory containing all necessary system files",
        required=True,
    )
    parser.add_argument(
        "--output_dir",
        help="Output directory",
        required=True,
    )
    parser.add_argument(
        "--mdconfig",
        help="Path to the MD configuration YAML file.",
        required=True,
    )
    args = parser.parse_args()

    config = utils.load_md_config(args.mdconfig)

    if not os.path.exists(args.system_dir):
        raise FileNotFoundError(f"Input directory not found: {args.system_dir}")

    os.makedirs(args.output_dir, exist_ok=True)
    system_data = dict(utils.get_system_data(args.system_dir))
    utils.dump_system_data(args.output_dir, system_data)
    utils.copy_pdb_files(args.system_dir, args.output_dir)
    utils.move_log_file(args.system_dir, args.output_dir)

    if not utils.system_data_present(args.system_dir) or not utils.pdb_present(
        args.system_dir,
        pdb_type=PDBType.FIXED,
    ):
        logger.warning("Skipping, since missing required files!")
        return

    cap_termini(args.system_dir, args.output_dir, config)

    logger.info("Terminus capping complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
