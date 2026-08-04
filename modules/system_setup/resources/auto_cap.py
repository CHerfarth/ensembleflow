# Adjusted from script written by Mohd Ibrahim
# Technical University of Munich
# Email: ibrahim.mohd@tum.de
import argparse
import logging
import os
import sys
import warnings

import MDAnalysis as mda
import numpy as np
from mdflow import utils
from mdflow.filenames import PDBType

# Suppress specific warnings from MDAnalysis
warnings.filterwarnings(
    "ignore",
)  # , category=UserWarning, module="MDAnalysis.coordinates.PDB")


logger = logging.getLogger(__name__)


def create_universe(n_atoms, name, resname, positions, resids, segid):

    u_new = mda.Universe.empty(
        n_atoms=n_atoms,
        n_residues=n_atoms,
        atom_resindex=np.arange(n_atoms),
        residue_segindex=np.arange(n_atoms),
        n_segments=n_atoms,
        trajectory=True,
    )  # necessary for adding coordinate

    u_new.add_TopologyAttr("name", name)
    u_new.add_TopologyAttr("resid", resids)
    u_new.add_TopologyAttr("resname", resname)
    u_new.atoms.positions = positions
    u_new.add_TopologyAttr("segid", n_atoms * [segid])
    u_new.add_TopologyAttr("chainID", n_atoms * [segid])

    return u_new


def get_nme_pos(end_residue):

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

    mid_point = (
        end_residue.positions[index_o] + end_residue.positions[index_ca]
    ) / 2

    # find vector connecting mid_point and C
    index_c = np.where(end_residue.names == "C")[0][0]
    vector = end_residue.positions[index_c] - mid_point
    vector /= np.sqrt(sum(vector**2))
    N_position = end_residue.positions[index_c] + 1.36 * vector
    ##
    C_position = N_position + 1.36 * vector

    return N_position, C_position


def get_ace_pos(end_residue):

    index_ca = np.where(end_residue.names == "CA")[0][0]
    index_n = np.where(end_residue.names == "N")[0][0]
    vector = end_residue.positions[index_n] - end_residue.positions[index_ca]
    vector /= np.sqrt(sum(vector**2))

    C1_position = end_residue.positions[index_n] + 1.36 * vector

    xa, ya, za = end_residue.positions[index_ca]
    xg, yg, zg = C1_position

    # arbritray unit vector
    # create an arbritray orientaiton for the ACE residue
    # does not really matter
    orientation = np.array(
        [2 * np.random.rand() - 1, 2 * np.random.rand() - 1, 2 * np.random.rand() - 1],
    )
    nx, ny, nz = orientation / np.sqrt(sum(orientation**2))

    ## The carbon and oxygen are placed on the vertices of an equilatrel triangle
    # with another vertex as the Nitrogen atom and the C as the centroid
    # The plane of the triangle is placed in an arbritrary orientation as defined before
    # The orientation does not matter
    ######################################
    x1 = xg - (xa - xg) / 2 + np.sqrt(3) * (ny * (za - zg) - nz * (ya - yg)) / 2
    y1 = yg - (ya - yg) / 2 + np.sqrt(3) * (nz * (xa - xg) - nx * (za - zg)) / 2
    z1 = zg - (za - zg) / 2 + np.sqrt(3) * (nx * (ya - yg) - ny * (xa - xg)) / 2

    ## second coordinate
    x2 = xg - (xa - xg) / 2 - np.sqrt(3) * (ny * (za - zg) - nz * (ya - yg)) / 2
    y2 = yg - (ya - yg) / 2 - np.sqrt(3) * (nz * (xa - xg) - nx * (za - zg)) / 2
    z2 = zg - (za - zg) / 2 - np.sqrt(3) * (nx * (ya - yg) - ny * (xa - xg)) / 2

    C2_position = np.array([x1, y1, z1])
    O_position = np.array([x2, y2, z2])

    ### rescale distances, the above points may be a bit far apart like 2.1 angstrom but usual bonds are 1.4 or so
    ## Therefore we shrink it
    #  C positinos

    vector = C2_position - C1_position
    vector /= np.sqrt(sum(vector**2))

    C2_position = C1_position + 1.36 * vector

    # O positions
    vector = O_position - C1_position
    vector /= np.sqrt(sum(vector**2))

    O_position = C1_position + 1.36 * vector

    return C1_position, C2_position, O_position


def auto_cap(system_dir, output_dir, config):

    file_handler = utils.add_system_specific_logger(
        logger=logger,
        system_dir=output_dir,
    )

    fixed_pdb_path = utils.get_pdb_filepath(system_dir, PDBType.FIXED)

    logger.info("Loading PDB into MDA")
    u = mda.Universe(fixed_pdb_path)
    u = u.select_atoms("protein and not name H* 1H* 2H* 3H*")

    # Access each fragment separately
    res_start = 0
    segment_universes = []

    for seg in u.segments:
        chain = u.select_atoms(f"segid {seg.segid}")

        # Add ACE
        logger.info("Adding ACE to chain ends")
        resid_c = chain.residues.resids[0]
        end_residue = u.select_atoms(f"segid {seg.segid} and resid {resid_c}")
        ace_positions = get_ace_pos(end_residue)
        ace_names = ["C", "CH3", "O"]
        resid = chain.residues.resids[0]
        kwargs = dict(
            n_atoms=len(ace_positions),
            name=ace_names,
            resname=len(ace_names) * ["ACE"],
            positions=ace_positions,
            resids=resid * np.ones(len(ace_names)),
            segid=chain.segids[0],
        )

        ace_universe = create_universe(**kwargs)

        # Add NME
        logger.info("Adding NME to chain ends")
        resid_c = chain.residues.resids[-1]
        end_residue = u.select_atoms(f"segid {seg.segid} and resid {resid_c}")

        nme_positions = get_nme_pos(end_residue)
        nme_names = ["N", "C"]

        resid = chain.residues.resids[-1] + 2

        kwargs = dict(
            n_atoms=len(nme_names),
            name=nme_names,
            resname=len(nme_names) * ["NME"],
            positions=nme_positions,
            resids=resid * np.ones(len(nme_names)),
            segid=chain.segids[0],
        )

        nme_universe = create_universe(**kwargs)
        ## Merge Universe
        if "OXT" in end_residue.names:
            index = np.where(end_residue.names == "OXT")[0][0]
            OXT = end_residue[index]

            Chain = u.select_atoms(f"segid {seg.segid} and not index {OXT.index}")

        else:
            Chain = u.select_atoms(f"segid {seg.segid}")

        ### Merge ACE, Protien and NME

        u_all = mda.Merge(ace_universe.atoms, Chain, nme_universe.atoms)

        # to renumber residues
        resids_ace = [res_start + 1, res_start + 1, res_start + 1]
        resids_pro = np.arange(
            resids_ace[0] + 1, Chain.residues.n_residues + resids_ace[0] + 1,
        )
        resids_nme = [resids_pro[-1] + 1, resids_pro[-1] + 1]

        u_all.atoms.residues.resids = np.concatenate(
            [resids_ace, resids_pro, resids_nme],
        )  # np.arange (1+res_start, len(u_all.atoms.residues.resids)+res_start+1)

        res_start = u_all.atoms.residues.resids[-1]

        segment_universes.append(u_all)

    ## Join all the universes
    all_uni = mda.Merge(*(seg.atoms for seg in segment_universes))

    capped_pdb_filepath = utils.get_pdb_filepath(output_dir, PDBType.CAPPED)
    all_uni.atoms.write(capped_pdb_filepath)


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

    auto_cap(args.system_dir, args.output_dir, config)

    logger.info("Auto Capping complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
