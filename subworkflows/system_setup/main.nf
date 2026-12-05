include { process_row } from  '../../modules/system_setup/process_row/main.nf'
include { extract_ligand } from '../../modules/ligand_parameterization/extract_ligand/main.nf'
include { protonate_ligand } from '../../modules/ligand_parameterization/protonate_ligand/main.nf'
include { parameterize_ligand } from '../../modules/ligand_parameterization/parameterize_ligand/main.nf'
include { extract_glycans } from '../../modules/glycan_parameterization/extract_glycans/main.nf'
include { prepare_glycans } from '../../modules/glycan_parameterization/prepare_glycans/main.nf'
include { fix_pdb } from  '../../modules/system_setup/fix_pdb/main.nf'
include { cap_termini } from  '../../modules/system_setup/cap_termini/main.nf'
include { relax_pdb } from  '../../modules/system_setup/relax_pdb/main.nf'
include { skip_relax } from  '../../modules/system_setup/skip_relax/main.nf'
include { protonate } from  '../../modules/system_setup/protonate/main.nf'
include { clean } from  '../../modules/system_setup/clean/main.nf'
include { solvate } from  '../../modules/system_setup/solvate/main.nf'
include { minimize_energy } from  '../../modules/system_setup/minimize_energy/main.nf'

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
        tuple val(id), path(input_csv)

    output:
        tuple val(id), path("rewritten.csv"), emit: csv
        tuple val(id), path("pdb_paths.txt"), emit: pdb_list
    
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

process stage_pdb_files {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"
    input:
        tuple val(id), path(pdb_file), val(staged_name)

    output:
        tuple val(id), path("${staged_name}")

    script:
    """
    cp ${pdb_file} ${staged_name}
    """
}

workflow SYSTEM_SETUP {
    main:
        input_csv = file(params.input_csv)
        md_config = file("${projectDir}/conf/md.yaml")
        ligand_templates_dir = file("${projectDir}/assets/ligand_templates")
        
        
        split_csvs = split_input_csv(input_csv).flatten()
            .map { csv -> tuple(csv.name.replaceAll(/\.csv$/, ''), csv) }

        prepared = prepare_pdb_inputs(split_csvs)
        csv_with_id = prepared.csv

        pdb_tuples = prepared.pdb_list
            .flatMap { id, pdb_list ->
                pdb_list.readLines()
                    .collect { line ->
                        def parts = line.trim().split('\t')
                        parts.size() == 2 ? tuple(id, file(parts[0]), parts[1]) : null
                    }
                    .findAll { it != null }
            }

        staged_systems = csv_with_id.join(stage_pdb_files(pdb_tuples))

        process_row(
            staged_systems,
            md_config,
            ligand_templates_dir
        )        


        extract_ligand(
            process_row.out,
            md_config
        )
        protonate_ligand(
            extract_ligand.out,
            md_config,
            ligand_templates_dir
        )
        parameterize_ligand(
            protonate_ligand.out,
            md_config,
            ligand_templates_dir
        )
        ligand_out = parameterize_ligand.out

        extract_glycans(
            process_row.out,
            md_config
        )

        fix_pdb(
            process_row.out,
            md_config
        )

        cap_termini(
            fix_pdb.out,
            md_config
        )

        md_config_map = new org.yaml.snakeyaml.Yaml().load(file("${projectDir}/conf/md.yaml").text)
        run_fastrelax = md_config_map["system_setup"]["run_fastrelax"] as Boolean

        if (run_fastrelax) {
            relax_pdb(
                cap_termini.out,
                md_config
            )
            relaxed = relax_pdb.out
        } else {
            skip_relax(
                cap_termini.out,
                md_config
            )
            relaxed = skip_relax.out
        }

        protonate(
            relaxed,
            md_config
        )

        clean(
            protonate.out,
            md_config
        )


        prepare_glycans(
            clean.out.join(extract_glycans.out),
            md_config
        )

        solvate(
            prepare_glycans.out.join(ligand_out),
            md_config,
            ligand_templates_dir
        )

        minimize_energy(
            solvate.out,
            md_config
        )

        // (step, system name) for every system each step produced output
        // for. A failed task is ignored (conf/*.config errorStrategy), so a
        // system simply stops appearing here; main.nf compares this against
        // the input CSV to report where each dropped system stopped.
        progress = channel.empty().mix(
            process_row.out.map         { name, _f -> tuple('process_row', name) },
            fix_pdb.out.map             { name, _f -> tuple('fix_pdb', name) },
            cap_termini.out.map         { name, _f -> tuple('cap_termini', name) },
            relaxed.map                 { name, _f -> tuple('relax', name) },
            protonate.out.map           { name, _f -> tuple('protonate', name) },
            clean.out.map               { name, _f -> tuple('clean', name) },
            extract_glycans.out.map     { name, _f -> tuple('extract_glycans', name) },
            prepare_glycans.out.map     { name, _f -> tuple('prepare_glycans', name) },
            extract_ligand.out.map      { name, _f -> tuple('extract_ligand', name) },
            protonate_ligand.out.map    { name, _f -> tuple('protonate_ligand', name) },
            parameterize_ligand.out.map { name, _f -> tuple('parameterize_ligand', name) },
            solvate.out.map             { name, _f -> tuple('solvate', name) },
            minimize_energy.out.map     { name, _f -> tuple('minimize_energy', name) }
        )

    emit:
        systems  = minimize_energy.out
        progress = progress
}