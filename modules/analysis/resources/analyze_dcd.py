#!/usr/bin/env python3
"""Dummy analysis module for production trajectories."""

import argparse
import logging
import os
import pickle
import sys
import traceback

import json #debugging 
import MDAnalysis
import numpy as np
from MDAnalysis.analysis import contacts, rms
from mdflow import utils
from tmscoring import get_tm

logger = logging.getLogger(__name__)



def _normalize_chain_list(value, field_name): #THIS IS A FUNCTION I ADDED- DEBUGGING 
    """
    Ensure chain fields are returned as a list of chainID strings.

    Handles cases where PKL stored:
      - "A"
      - '["B"]'
      - ["B", "C"]
    """
    if value is None:
        return []

    if isinstance(value, list):
        return [str(x).strip() for x in value if str(x).strip()]

    if isinstance(value, str):
        s = value.strip()
        if not s:
            return []
        if s.startswith("[") and s.endswith("]"):
            try:
                parsed = json.loads(s)
            except json.JSONDecodeError:
                # fallback: treat as a single chainID (better than exploding)
                logger.warning("Could not JSON-parse %s=%r; treating as single chain", field_name, value)
                return [s]
            if isinstance(parsed, list):
                return [str(x).strip() for x in parsed if str(x).strip()]
            return [str(parsed).strip()] if str(parsed).strip() else []
        return [s]

    # unknown type
    return [str(value).strip()] if str(value).strip() else []



def _safe_filesize(path):
    try:
        return os.path.getsize(path)
    except OSError:
        return 0


def calculate_tm(u):
    selection = u.select_atoms("all")
    u.trajectory[0]
    coords_first = selection.positions

    u.trajectory[-1]
    coords_last = selection.positions

    # Calculate TM-score
    return get_tm(coords_first, coords_last)


def calculate_interface_rmsd(u, lig_chains, rec_chains, interface_cutoff):
    ligand = u.select_atoms(f"chainID {' '.join(lig_chains)}")
    receptor = u.select_atoms(f"chainID {' '.join(rec_chains)}")
    u.trajectory[0]
    interface_residues = receptor.select_atoms(
        f"around {interface_cutoff} global group ligand",
        ligand=ligand,
    )

    print(f"Number of interface residues: {interface_residues.n_residues}")
    print(f"Interface residues: {interface_residues.residues.resids}")

    # Calculate RMSD of interface between first and last frame
    u.trajectory[0]
    pos_first = interface_residues.positions.copy()

    u.trajectory[-1]
    pos_last = interface_residues.positions.copy()
    return rms.rmsd(pos_last, pos_first, superposition=True)


def calculate_diff_radius_of_gyration(u):
    selection = u.select_atoms("all")
    u.trajectory[0]
    rg_first = selection.radius_of_gyration()

    u.trajectory[-1]
    rg_last = selection.radius_of_gyration()

    return rg_last - rg_first


def calculate_tm_score(universe, selection="name CA"):
    atoms = universe.select_atoms(selection)

    # Store first frame coordinates
    universe.trajectory[0]
    ref_coords = atoms.positions.copy()

    # Get last frame coordinates
    universe.trajectory[-1]
    mobile_coords = atoms.positions.copy()

    # Align mobile to reference using Kabsch algorithm
    # Calculate centroid
    ref_centroid = ref_coords.mean(axis=0)
    mobile_centroid = mobile_coords.mean(axis=0)

    # Center coordinates
    ref_centered = ref_coords - ref_centroid
    mobile_centered = mobile_coords - mobile_centroid

    # Calculate rotation matrix using SVD
    H = mobile_centered.T @ ref_centered
    U, S, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T

    # Correct for reflection
    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1
        R = Vt.T @ U.T

    # Apply rotation and translation
    mobile_aligned = (mobile_centered @ R) + ref_centroid

    # Calculate distances after alignment
    distances = np.sqrt(np.sum((mobile_aligned - ref_coords) ** 2, axis=1))

    # TM-score calculation
    L = len(ref_coords)
    d0 = 1.24 * (L - 15) ** (1 / 3) - 1.8  # Length-dependent distance scale

    # TM-score formula
    return np.sum(1 / (1 + (distances / d0) ** 2)) / L


def calculate_diff_com_distance(u, lig_chains, rec_chains):
    logger.info(
        """Calculating COM distance difference between
            ligand chains %s and receptor chains %s""",
        lig_chains,
        rec_chains,
    )
    ligand = u.select_atoms(f"chainID {' '.join(lig_chains)}")
    receptor = u.select_atoms(f"chainID {' '.join(rec_chains)}")

    distances = []
    for ts in u.trajectory:
        com_ligand = ligand.center_of_mass()
        com_receptor = receptor.center_of_mass()
        distance = np.linalg.norm(com_ligand - com_receptor)
        distances.append(distance)

    distances = np.array(distances)

    # Get first and last frame distances
    distance_first = distances[0]
    distance_last = distances[-1]

    # Calculate average distance
    distance_average = np.mean(distances)

    # Calculate normalized difference
    distance_difference = distance_last - distance_first
    return distance_difference / distance_average


def calculate_contact_score(u, lig_chains, rec_chains, contact_cutoff):
    ligand = u.select_atoms(f"chainID {' '.join(lig_chains)}")
    receptor = u.select_atoms(f"chainID {' '.join(rec_chains)}")

    # Calculate number of contacts for all frames
    contact_counts = []
    for ts in u.trajectory:
        # Calculate distances between all ligand-receptor atom pairs
        dist_array = contacts.distance_array(ligand.positions, receptor.positions)

        # Count contacts within cutoff
        n_contacts = np.sum(dist_array < contact_cutoff)
        contact_counts.append(n_contacts)

    contact_counts = np.array(contact_counts)

    # Get first and last frame contact counts
    contacts_first = contact_counts[0]
    contacts_last = contact_counts[-1]

    # Calculate average contacts
    contacts_average = np.mean(contact_counts)

    # Calculate normalized difference
    contacts_difference = contacts_last - contacts_first
    return contacts_difference / contacts_average


def get_universe(dcd_path, pdb_path, complex_dict):
    # Load the full universe first
    u_full = MDAnalysis.Universe(pdb_path)

    # Apply the same selection used when writing the DCD
    heavy_atoms = u_full.select_atoms("not type H and not resname HOH WAT")

    # Create a new universe with only heavy atoms using Merge
    u = MDAnalysis.Merge(heavy_atoms)
    u.load_new(dcd_path)

    logger.info(
        "Loaded Universe with %d atoms and %d frames",
        len(u.atoms),
        len(u.trajectory),
    )
    return u


def analyze(name, input_dir, output_base_dir, config):
    output_dir = os.path.join(output_base_dir, name)
    os.makedirs(output_dir, exist_ok=True)
    output_log_path = os.path.join(output_dir, f"{name}.log")
    file_handler = utils.add_complex_specific_logger(logger, name, output_log_path)

    analysis_cfg = config["analysis"]

    try:
        dcd_path = os.path.join(input_dir, f"{name}.dcd")
        pkl_path = os.path.join(input_dir, f"{name}.pkl")
        pdb_path = os.path.join(input_dir, f"{name}.pdb")

        if (
            not os.path.exists(dcd_path)
            or not os.path.exists(pdb_path)
            or not os.path.exists(pkl_path)
        ):
            logger.warning(
                "Skipping %s: missing DCD, PDB, or PKL file %s, %s, %s",
                name,
                dcd_path,
                pdb_path,
                pkl_path,
            )
            return

        with open(pkl_path, "rb") as handle:
            complex_dict = pickle.load(handle)

        u = get_universe(dcd_path, pdb_path, complex_dict)

        logger.info("Running analysis for %s", name)
        lig_chains = _normalize_chain_list(complex_dict.get("ligand_chains", []), "ligand_chains")
        rec_chains = _normalize_chain_list(complex_dict.get("receptor_chains", []), "receptor_chains") #changed dubugging normalize chains to ensure theyre always lsit 
        logger.info("Ligand chains: %s | Receptor chains: %s", lig_chains, rec_chains)
        
        
        ###lig_chains = complex_dict.get("ligand_chains",results/produced/complexes/ [])
        ###rec_chains = complex_dict.get("receptor_chains", [])
        
        # tm_score = calculate_tm(u)
        interface_rmsd = calculate_interface_rmsd(
            u,
            lig_chains,
            rec_chains,
            interface_cutoff=analysis_cfg["interface_cutoff"],
        )
        diff_rg = calculate_diff_radius_of_gyration(u)
        tm_score = calculate_tm_score(u)
        diff_com_distance = calculate_diff_com_distance(u, lig_chains, rec_chains)
        contact_score = calculate_contact_score(
            u,
            lig_chains,
            rec_chains,
            contact_cutoff=analysis_cfg["contact_cutoff"],
        )

        complex_dict.update(
            {
                "tm_score": tm_score,
                "interface_rmsd": interface_rmsd,
                "diff_radius_of_gyration": diff_rg,
                "diff_com_distance": diff_com_distance,
                "contact_score": contact_score,
            },
        )

        output_pkl = os.path.join(output_dir, f"{name}.pkl")
        with open(output_pkl, "wb") as handle:
            pickle.dump(complex_dict, handle)

        logger.info("Analysis complete for %s", name)
    except Exception as exc:
        logger.error("Failed analysis for %s: %s", name, exc)
        logger.error(traceback.format_exc())
    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


def main():
    parser = argparse.ArgumentParser(
        description="",
    )

    parser.add_argument(
        "--input_dir",
        help="",
        required=True,
    )
    parser.add_argument(
        "--output_dir",
        help="",
        required=True,
    )
    parser.add_argument(
        "--mdconfig",
        help="Path to the MD configuration YAML file.",
        required=True,
    )
    args = parser.parse_args()

    # Load MD configuration
    config = utils.load_md_config(args.mdconfig)

    # Iterate over all directories in input_dir
    if not os.path.exists(args.input_dir):
        raise FileNotFoundError(f"Input directory not found: {args.input_dir}")

    input_dirs = [
        os.path.join(args.input_dir, d)
        for d in os.listdir(args.input_dir)
        if os.path.isdir(os.path.join(args.input_dir, d))
    ]

    if not input_dirs:
        logger.warning(f"No subdirectories found in {args.input_dir}")

    for input_subdir in input_dirs:
        name = os.path.basename(input_subdir)
        if not os.path.exists(os.path.join(input_subdir, f"{name}.log")):
            logger.warning(
                f"Skipping {name}: Missing log file in {input_subdir}",
            )
            continue
        utils.copy_complex_files(
            name,
            input_subdir,
            os.path.join(args.output_dir, name),
        )
        required_files = [f"{name}.dcd", f"{name}.pdb", f"{name}.pkl", f"{name}.log"]
        missing_files = [
            f
            for f in required_files
            if not os.path.exists(os.path.join(input_subdir, f))
        ]
        if missing_files:
            logger.warning(
                f"Skipping {name}: Missing required files in \
                    {input_subdir}: {', '.join(missing_files)}",
            )
            continue
        analyze(name, input_subdir, args.output_dir, config)

    logger.info("All analyses complete.")


if __name__ == "__main__":
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)

    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("%(levelname)s: %(message)s")
    console_handler.setFormatter(console_formatter)
    root_logger.addHandler(console_handler)
    main()
