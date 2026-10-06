include { LIGAND_PARAMETERIZATION } from '../ligand_parameterization/main.nf'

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
    cp "${pdb_file}" "${staged_name}"
    """
}

process process_row {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_low'
    input:
        tuple val(run_id), path(input_csv), path(pdb_files)
        path py_script
        path md_config
        path ligand_templates_dir

    output:
        tuple env('SYSTEM_NAME'), path("processed/*")

    script:
        """
        mkdir -p processed

        python3 ${py_script} --csv_file ${input_csv} --output_dir processed --mdconfig ${md_config} --name_output SYSTEM_NAME --ligand_templates_dir "${ligand_templates_dir}"
        export SYSTEM_NAME=\$(cat SYSTEM_NAME)
        """
}

process fix_pdb {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_low'
    input:
        tuple val(name), path('input/*')
        path py_script
        path md_config

    output:
        tuple val(name), path("fixed/*")

    script:
        """
        mkdir -p fixed

        python3 ${py_script} --system_dir input --output_dir fixed --mdconfig ${md_config} 
        """
}

process cap_termini {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_low'
    input:
        tuple val(name), path('input/*')
        path py_script
        path md_config

    output:
        tuple val(name), path("capped/*")

    script:
        """
        mkdir -p capped

        python3 ${py_script} --system_dir input --output_dir capped --mdconfig ${md_config}
        """
}

process relax_pdb {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_medium'
    input:
        tuple val(name), path('input/*')
        path py_script
        path md_config

    output:
        tuple val(name), path("relaxed/*")

    script:
        """
        mkdir -p relaxed

        python3 ${py_script} --system_dir input --output_dir relaxed --mdconfig ${md_config}
        """
}

process skip_relax {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_low'
    input:
        tuple val(name), path('input/*')
        path py_script
        path md_config

    output:
        tuple val(name), path("relaxed/*")

    script:
        """
        mkdir -p relaxed

        python3 ${py_script} --system_dir input --output_dir relaxed --mdconfig ${md_config}
        """
}

process protonate {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_medium'
    input:
        tuple val(name), path('input/*')
        path py_script
        path md_config

    output:
        tuple val(name), path("protonated/*")

    script:
        """
        mkdir -p protonated

        python3 ${py_script} --system_dir input --output_dir protonated --mdconfig ${md_config} 
        """
}

process clean {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_low'
    input:
        tuple val(name), path('input/*')
        path py_script
        path fixup_script
        path md_config

    output:
        tuple val(name), path("cleaned/*")

    script:
        """
        python3 ${py_script} --system_dir input --output_dir cleaned --mdconfig ${md_config}

        echo "============= Running pdb4amber ==================" >> cleaned/log.log
        pdb4amber -i cleaned/04b_renumbered.pdb -o cleaned/05_reduced.pdb --reduce >> cleaned/log.log 2>&1

        echo "============= Fixing LYN/CYM/HIP titratable hydrogens ==================" >> cleaned/log.log
        python3 ${fixup_script} --system_dir cleaned >> cleaned/log.log 2>&1
        """
}

process solvate {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_medium'
    input:
        tuple val(name), path('input/*'), path('ligand/*')
        path py_script
        path tleap_file_1
        path tleap_file_2
        path md_config
        path ligand_templates_dir

    output:
        tuple val(name), path("solvated/*")

    script:
        """
        mkdir -p solvated
        mkdir -p temp

        cp -L ${tleap_file_1} tleap_1.in
        cp -L ${tleap_file_2} tleap_2.in

        python3 ${py_script} --system_dir input --ligand_dir ligand --output_dir temp --stage 1 --tleap_file tleap_1.in --mdconfig ${md_config} --ligand_templates_dir "${ligand_templates_dir}"
        echo "============= Running tleap (stage 1) ==================" >> temp/log.log
        tleap -f tleap_1.in >> temp/log.log 2>&1

        python3 ${py_script} --system_dir temp --ligand_dir ligand --output_dir solvated --stage 2 --tleap_file tleap_2.in --mdconfig ${md_config} --ligand_templates_dir "${ligand_templates_dir}"
        echo "============= Running tleap (stage 2) ==================" >> solvated/log.log
        tleap -f tleap_2.in >> solvated/log.log 2>&1
        """
}

process minimize_energy {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_medium'
    label 'process_gpu'
    input:
        tuple val(name), path('input/*')
        path py_script
        path md_config

    output:
        tuple val(name), path("system_setup/*")

    script:
        """
        mkdir -p system_setup

        python3 ${py_script} --system_dir input --output_dir system_setup --mdconfig ${md_config} 
        """
}


workflow SYSTEM_SETUP {
    main:
        input_csv = file(params.input_csv)
        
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

        md_config = file("${projectDir}/conf/md.yaml")
        ligand_templates_dir = file("${moduleDir}/../ligand_parameterization/resources/ligand_templates")

        script = file("${moduleDir}/resources/process_row.py")
        process_row(
            csv_with_id.join(stage_pdb_files(pdb_tuples)),
            script,
            md_config,
            ligand_templates_dir
        )

        LIGAND_PARAMETERIZATION(process_row.out)
        ligand_out = LIGAND_PARAMETERIZATION.out

        script = file("${moduleDir}/resources/fix_pdb.py")
        fix_pdb(
            process_row.out,
            script,
            md_config
        )

        script = file("${moduleDir}/resources/cap_termini.py")
        cap_termini(
            fix_pdb.out,
            script,
            md_config
        )

        md_config_map = new org.yaml.snakeyaml.Yaml().load(file("${projectDir}/conf/md.yaml").text)
        run_fastrelax = md_config_map["system_setup"]["run_fastrelax"] as Boolean

        if (run_fastrelax) {
            script = file("${moduleDir}/resources/fastrelax.py")
            relax_pdb(
                cap_termini.out,
                script,
                md_config
            )
            relaxed = relax_pdb.out
        } else {
            script = file("${moduleDir}/resources/skip_relax.py")
            skip_relax(
                cap_termini.out,
                script,
                md_config
            )
            relaxed = skip_relax.out
        }

        script = file("${moduleDir}/resources/protonation.py")
        protonate(
            relaxed,
            script,
            md_config
        )

        script = file("${moduleDir}/resources/renumber_residues.py")
        fixup_script = file("${moduleDir}/resources/fix_titratable_hydrogens.py")
        clean(
            protonate.out,
            script,
            fixup_script,
            md_config
        )


        script = file("${moduleDir}/resources/prepare_tleap.py")
        tleap_file_1 = file("${moduleDir}/resources/tleap_1_template.in")
        tleap_file_2 = file("${moduleDir}/resources/tleap_2_template.in")
        solvate(
            clean.out.join(ligand_out),
            script,
            tleap_file_1,
            tleap_file_2,
            md_config,
            ligand_templates_dir
        )

        script = file("${moduleDir}/resources/minimize_energy.py")
        minimize_energy(
            solvate.out,
            script,
            md_config
        )

    emit:
        minimize_energy.out
}