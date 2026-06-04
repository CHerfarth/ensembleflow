import os
import shutil
import csv


def make_replicas(pdb_names, input_copy_csv, n_replicas):
    output_csv = "../input.csv"

    with open(input_copy_csv, "r") as f:
        reader = csv.reader(f)
        rows = list(reader)

    header = rows[0]
    data_rows = rows[1:]
    # print(data_rows)
    name_idx = header.index("name")
    pdb_idx = header.index("pdb_path")

    new_rows = [header]
    for row in data_rows:
        if len(row) <= pdb_idx:
            continue  # Skip rows that don't have enough columns
        # print(len(row))
        pdb_path = row[pdb_idx]
        if pdb_path in pdb_names:
            stem = os.path.splitext(pdb_path)[0]
            for i in range(1, n_replicas + 1):
                new_row = row.copy()
                new_row[name_idx] = f"{i}_{stem}"
                new_row[pdb_idx] = f"{i}_{pdb_path}"
                new_rows.append(new_row)
        else:
            continue

    with open(output_csv, "w", newline="") as f:
        writer = csv.writer(f, quoting=csv.QUOTE_MINIMAL)
        writer.writerows(new_rows)
    print(f"Updated CSV: {output_csv}")

    for pdb_name in pdb_names:
        if not os.path.exists(pdb_name):
            print(f"Warning: {pdb_name} not found, skipping.")
            continue
        stem = os.path.splitext(pdb_name)[0]
        for i in range(1, n_replicas + 1):
            rep_pdb = f"{i}_{stem}.pdb"
            shutil.copy2(pdb_name, rep_pdb)
            print(f"Created: {rep_pdb}")


if __name__ == "__main__":
    pdb_names = [
        "2bnr_04_4000_145_0_11.pdb",
        "rif_normal_EHEE_11194_000000016_0001_0001.pdb",
    ]
    input_copy_csv = "../input_copy.csv"
    n_replicas = 10

    make_replicas(pdb_names, input_copy_csv, n_replicas)
