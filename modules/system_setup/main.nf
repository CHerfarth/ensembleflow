process split_input_csv {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"
    input:
        path input_csv 
    
    output:
        path "split_csvs/*.csv"
    
    script:
    """
    mkdir -p split_csvs
    python3 - <<'PY'
import csv, os
CHUNK_SIZE = 1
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

/*
 * 2. Prepare PDB inputs for staging.
 * Reads the CSV, extracts PDB paths, rewrites CSV with local filenames,
 * and outputs the list of original PDB paths for Nextflow to stage.
 */
process prepare_pdb_inputs {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"
    input:
        path input_csv
    
    output:
        path "rewritten.csv", emit: csv
        path "pdb_paths.txt", emit: pdb_list
    
    script:
    """
    python3 - <<'PY'
import csv
import os

# Directory to search for PDB files
input_dir = "${params.input_dir}"

with open("${input_csv}", newline='', encoding='utf-8-sig') as infile:
    reader = csv.DictReader(infile)
    fieldnames = reader.fieldnames
    rows = list(reader)

# Collect unique PDB paths and create mapping to staged filenames
# Use {name}_{basename} to avoid collisions
pdb_paths = []
for row in rows:
    original_path = os.path.join(input_dir, row["pdb_path"])
    name = row["name"]
    basename = os.path.basename(original_path)
    # Create unique staged filename: name_basename
    staged_name = f"{name}_{basename}"
    pdb_paths.append((original_path, staged_name))
    row["pdb_path"] = staged_name

# Write rewritten CSV with local filenames
with open("rewritten.csv", 'w', newline='') as outfile:
    writer = csv.DictWriter(outfile, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(rows)

# Write original PDB paths (one per line) for Nextflow to collect
with open("pdb_paths.txt", "w") as f:
    for original_path, staged_name in pdb_paths:
        line = str(original_path) + "\\t" + str(staged_name) + "\\n"
        f.write(line)

print(f"PREPARE_PDB_DEBUG: Processed {len(rows)} rows, {len(pdb_paths)} PDB files")
PY
    """
}

process system_setup {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    /* label 'process_medium' commented out to make sure the chk is built w CUDA*/
    label 'process_long'
    label 'process_gpu'

    input:
        tuple val(run_id), path(input_csv)
        path py_script
        path md_config
        path pdb_files

    output:
        tuple val(run_id), path("systems/*")

    script:
        """
        mkdir -p systems

        python3 ${py_script} --csv_file ${input_csv} --output_dir systems --mdconfig ${md_config}
        """
}

process stage_pdb_files {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"
    input:
        tuple path(pdb_file), val(staged_name)
    
    output:
        path "${staged_name}"
    
    script:
    """
    cp "${pdb_file}" "${staged_name}"
    """
}

workflow SYSTEM_SETUP {
    main:
        input_csv = file(params.input_csv)
        
        split_csvs = split_input_csv(input_csv).flatten()
        
        prepared = prepare_pdb_inputs(split_csvs)
        csv_with_id = prepared.csv.map { csv -> tuple(UUID.randomUUID().toString(), csv) }
        
        pdb_tuples = prepared.pdb_list
            .splitText()
            .map { line ->
                def parts = line.trim().split('\t')
                if (parts.size() == 2) {
                    def original_path = parts[0]
                    def staged_name = parts[1]
                    tuple(file(original_path), staged_name)
                }
            }
            .filter { it != null }
        
        staged_pdbs = stage_pdb_files(pdb_tuples).collect()
        
        min_energy_script = file("${moduleDir}/resources/minimize_energy.py")
        
        md_config = file("${projectDir}/conf/md.yaml")


        system_setup(csv_with_id, min_energy_script, md_config, staged_pdbs)
        systems = system_setup.out.flatMap{ id, dirs ->
            dirs.collect { dir ->
                tuple(id, dirs.size(), dir)
            }
        }
        

    emit:
        systems
}
