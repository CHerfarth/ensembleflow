#!/usr/bin/env python3
import csv
import os
import argparse
import traceback
import utils
import sys
from Bio import PDB


def merge_chains(model, ligand_chain_ids, receptor_chain_ids):
    """
    Creates a new PDB model with merged ligand (-> 'A') and receptor (-> 'B') chains.
    Residues in new chains are renumbered starting from 1.
    Other chains are preserved with their original IDs.

    Args:
        model (Bio.PDB.Model): The original PDB model.
        ligand_chain_ids (set): A set of chain IDs to merge into chain 'A'.
        receptor_chain_ids (set): A set of chain IDs to merge into chain 'B'.

    Returns:
        Bio.PDB.Model: A new model with the merged chains.
    """
    new_model = PDB.Model.Model(0)

    # Create new chains
    new_chain_A = PDB.Chain.Chain("A")
    new_chain_B = PDB.Chain.Chain("B")
    other_chains_to_add = []
    ligand_res_counter = 1
    receptor_res_counter = 1

    for chain in model:
        if chain.id in ligand_chain_ids:
            # Add all residues to new chain A, renumbering them
            for residue in chain.get_residues():
                new_residue = residue.copy()
                # Set new residue ID: (hetfield, sequence_identifier, insertion_code)
                new_residue.id = (residue.id[0], ligand_res_counter, residue.id[2])
                new_chain_A.add(new_residue)
                ligand_res_counter += 1
            print(f"  Merged chain {chain.id} into new chain A")

        elif chain.id in receptor_chain_ids:
            # Add all residues to new chain B, renumbering them
            for residue in chain.get_residues():
                new_residue = residue.copy()
                new_residue.id = (residue.id[0], receptor_res_counter, residue.id[2])
                new_chain_B.add(new_residue)
                receptor_res_counter += 1
            print(f"  Merged chain {chain.id} into new chain B")

        else:
            # This is not a ligand or receptor chain, keep it as is
            other_chains_to_add.append(chain.copy())

    # Add the new chains to the new model
    if not new_chain_A.has_id(" "):  # Check if any residues were added
        new_model.add(new_chain_A)
    else:
        print(
            "  Warning: No ligand residues found or added to chain A.", file=sys.stderr
        )

    if not new_chain_B.has_id(" "):  # Check if any residues were added
        new_model.add(new_chain_B)
    else:
        print(
            "  Warning: No receptor residues found or added to chain B.",
            file=sys.stderr,
        )

    return new_model


def process_pdb_row(row):
    name = row["name"]
    pdb_path = row["pdb_path"]
    receptor_chains = row["receptor_chains"]
    ligand_chains = row["ligand_chains"]

    print(f"Processing PDB: {pdb_path} for complex: {name}")

    c = utils.load_single_complex_from_pdb(pdb_path)
    print(c.report())

    return 1


def main():
    parser = argparse.ArgumentParser(
        description="Process a CSV file to mutate and merge chains in PDB files.",
    )

    parser.add_argument(
        "--csv_file",
        help="Path to the input CSV file.",
        required=True,
    )
    parser.add_argument(
        "--output_dir",
        required=True,
    )
    args = parser.parse_args()

    if not os.path.exists(args.csv_file):
        print(f"Error: Input CSV file not found: {args.csv_file}", file=sys.stderr)
        raise FileNotFoundError(f"Input CSV file not found: {args.csv_file}")

    # Create output directory if it doesn't exist
    os.makedirs(args.output_dir, exist_ok=True)

    # Process the CSV
    complexes = list()
    with open(args.csv_file, mode="r", encoding="utf-8-sig") as f:
        # Use DictReader to read columns by header name
        reader = csv.DictReader(f)
        for row in reader:
            c = process_pdb_row(row)
            assert c is not None
            complexes.append(c)

    print("Number of complexes processed:", len(complexes))

    to_be_repredicted = [c for c in complexes if c.info["repredict_structure"]]
    not_to_be_repredicted = [c for c in complexes if not c.info["repredict_structure"]]

    print(f"  Complexes to be repredicted: {len(to_be_repredicted)}")
    print(f"  Complexes not to be repredicted: {len(not_to_be_repredicted)}")

    reprediction_folder = os.path.join(args.output_dir, "to_be_repredicted")
    os.makedirs(reprediction_folder, exist_ok=True)

    no_reprediction_folder = os.path.join(args.output_dir, "not_to_be_repredicted")
    os.makedirs(no_reprediction_folder, exist_ok=True)

    for c in to_be_repredicted:
        output_path = os.path.join(reprediction_folder, f"{c.info['binder_id']}.cmplx")
        if os.path.exists(output_path):
            raise FileExistsError(f"Output file already exists: {output_path}")
        else:
            utils.save_complex(c, output_path)
            print(f"Saved complex for reprediction: {output_path}")
        utils.save_complex(c, output_path)
        print(f"Saved complex for reprediction: {output_path}")
    for c in not_to_be_repredicted:
        output_path = os.path.join(
            no_reprediction_folder, f"{c.info['binder_id']}.cmplx"
        )
        if os.path.exists(output_path):
            raise FileExistsError(f"Output file already exists: {output_path}")
        else:
            utils.save_complex(c, output_path)
            print(f"Saved complex for reprediction: {output_path}")
        utils.save_complex(c, output_path)
        print(f"Saved complex without reprediction: {output_path}")

    print("\nProcessing complete.")


if __name__ == "__main__":
    main()
