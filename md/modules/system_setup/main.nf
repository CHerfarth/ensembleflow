process split_input_csv {
    input:
        path input_csv 
    
    output:
        path "split_csvs/*.csv"
    
    script:
    """
    mkdir -p split_csvs
    python3 - <<'PY'
import csv, os
CHUNK_SIZE = ${params.calculation_batch_size}
total_rows = 0
with open("${input_csv}", newline='') as infile:
    reader = csv.reader(infile)
    header = next(reader)
    chunk_idx = 0
    rows = []
    for i, row in enumerate(reader, 1):
        rows.append(row)
        total_rows += 1
        if i % CHUNK_SIZE == 0:
            out_path = f"split_csvs/part_{chunk_idx:04d}.csv"
            with open(out_path, 'w', newline='') as out:
                writer = csv.writer(out)
                writer.writerow(header)
                writer.writerows(rows)
            rows = []
            chunk_idx += 1
    # write remaining
    if rows:
        out_path = f"split_csvs/part_{chunk_idx:04d}.csv"
        with open(out_path, 'w', newline='') as out:
            writer = csv.writer(out)
            writer.writerow(header)
            writer.writerows(rows)
            
print(f"SPLIT_CSV_DEBUG: Total rows processed: {total_rows}")
print(f"SPLIT_CSV_DEBUG: Total chunks created: {chunk_idx + 1}")
PY
    """
}


process system_setup {
    conda params.conda_env
    input:
        path input_csv
    output:
        path "setup/*" 

    publishDir {params.data_dir}, mode: 'copy', pattern: "*.pkl"

    script:
        """
        mkdir -p setup
        python3 ${moduleDir}/resources/minimize_energy.py --csv_file ${input_csv} --output_dir setup 
        """
}

workflow SYSTEM_SETUP {
    main:
        input_csv = file(params.input_csv)
        split_csvs = split_input_csv(input_csv).flatten().take(2)
        minimized = system_setup(split_csvs)

    emit:
        minimized
}