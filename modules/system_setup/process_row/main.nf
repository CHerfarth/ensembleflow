process process_row {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_low'

    input:
        tuple val(run_id), path(input_csv), path(pdb_files)
        path md_config
        path ligand_templates_dir

    output:
        tuple env('SYSTEM_NAME'), path("processed/*")

    script:
        """
        mkdir -p processed

        python3 ${moduleDir}/resources/process_row.py --csv_file ${input_csv} --output_dir processed --mdconfig ${md_config} --name_output SYSTEM_NAME --ligand_templates_dir "${ligand_templates_dir}"
        export SYSTEM_NAME=\$(cat SYSTEM_NAME)
        """
}

