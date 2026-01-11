/* * 1. No changes needed here. 
 * Inline scripts are automatically safe because they are 
 * written into the .command.sh wrapper which is mounted by default.
 */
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

/* * 2. REFACTORED PROCESS
 * Now accepts the python script as a file input.
 */
process system_setup {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_medium'

    input:
        path input_csv
        path py_script  

    output:
        path "complexes/*" 

    script:
        """
        which python
        mkdir -p complexes
        
        # CHANGED: We now run the staged input file directly.
        # Nextflow ensures 'py_script' is present in the working directory.
        python3 ${py_script} --csv_file ${input_csv} --output_dir complexes 
        """
}

workflow SYSTEM_SETUP {
    main:
        input_csv = file(params.input_csv)
        
        // Split the CSV
        split_csvs = split_input_csv(input_csv).flatten().take(1)
        
        // NEW: Create a file object for the resource script.
        // ${moduleDir} ensures we find it correctly on the host relative to this file.
        min_energy_script = file("${moduleDir}/resources/minimize_energy.py")

        // CHANGED: Pass the script file to the process
        system_setup(split_csvs, min_energy_script)

    emit:
        system_setup.out 
}