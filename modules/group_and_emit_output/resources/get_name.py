import argparse

from mdflow import utils


def main():
    parser = argparse.ArgumentParser(
        description="Process a CSV file to mutate \
                and merge chains in PDB files.",
    )

    parser.add_argument(
        "--system_dir",
        help="Directory containing all necessary system files",
        required=True,
    )
    args = parser.parse_args()
    name = utils.get_system_data(args.system_dir)["name"]
    print(name)


if __name__ == "__main__":
    main()
