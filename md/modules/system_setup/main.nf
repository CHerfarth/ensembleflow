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
        path "setup/*.{pdb,pkl,dcd,chk}" 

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
        system_setup(split_csvs)

        // Handle the channel manipulation
        grouped = system_setup.out
           .flatMap { file_list ->
            // 1. Group files by their ID (simpleName) *locally* inside this list
            // Result: [ A:[A.txt, A.pdb], B:[B.txt, B.pdb] ]
            def grouped_map = file_list.groupBy { it.simpleName }

            // 2. Transform into the tuples you want to emit
            return grouped_map.collect { id, files ->
                def pdb = files.find { it.name.endsWith('.pdb') }
                def sim = files.find { it.name.endsWith('.chk') }
                def traj = files.find { it.name.endsWith('.dcd') }
                def data = files.find { it.name.endsWith('.pkl') }
                
                // This tuple is emitted immediately to the next process
                return tuple(id, pdb, sim, traj, data)
            }
        }.buffer(params.calculation_batch_size, remainder: true)
        .map { batch -> batch.transpose() }

    emit:
        grouped
}