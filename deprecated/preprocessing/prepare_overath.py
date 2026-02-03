import argparse
import logging

import pandas as pd

logger = logging.getLogger(__name__)


def transform_csv(input_file, output_file, pdb_dir_path):
    # Read the input CSV file
    df = pd.read_csv(input_file)

    df["name"] = df["binder_id"]
    df["ligand_chains"] = df["binder_chain"]
    df["receptor_chains"] = df["target_chains"]

    # Add 'pdb_path' column
    df["pdb_path"] = df["binder_id"].apply(lambda x: f"{pdb_dir_path}/{x}.pdb")

    # Drop the old 'binder_id' column
    df = df.drop(columns=["binder_id"])

    # Write the transformed data to a new CSV file
    df.to_csv(output_file, index=False)
    logger.info("Successfully transformed and saved to %s", output_file)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    parser = argparse.ArgumentParser(
        description='Transform a CSV file by replacing "binder_id" with "name" and \
            adding a "pdb_path" column.',
    )
    parser.add_argument(
        "--input_file",
        required=True,
        type=str,
        help="Path to the input CSV file",
    )
    parser.add_argument(
        "--output_file",
        required=True,
        type=str,
        help="Path to the output CSV file",
    )
    parser.add_argument(
        "--pdb_dir_path",
        required=True,
        type=str,
        help="Directory path for PDB files",
    )

    args = parser.parse_args()

    transform_csv(args.input_file, args.output_file, args.pdb_dir_path)
