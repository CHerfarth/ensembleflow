import csv
import os
import argparse
import sys
import utils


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

    # Validate paths
    if not os.path.exists(args.csv_file):
        print(f"Error: Input CSV file not found: {args.csv_file}", file=sys.stderr)
        sys.exit(1)

    if not os.path.isdir(args.pdb_dir):
        print(f"Error: PDB directory not found: {args.pdb_dir}", file=sys.stderr)
        sys.exit(1)

    # Create output directory if it doesn't exist
    os.makedirs(args.output_dir, exist_ok=True)

    # Process the CSV
    complexes = list()
    with open(args.csv_file, mode="r", encoding="utf-8-sig") as f:
        # Use DictReader to read columns by header name
        reader = csv.DictReader(f)
        for row in reader:
            c = process_pdb_row(row, args.pdb_dir)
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
