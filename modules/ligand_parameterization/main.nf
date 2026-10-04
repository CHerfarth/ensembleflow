/*
 * Parameterizes one small-molecule ligand per system (GAFF2 atom types,
 * AM1-BCC charges via antechamber), independently of the protein track in
 * modules/system_setup. Rows without a `ligand_resname` set flow through
 * as no-ops - every step checks system_data["has_ligand"] and just carries
 * system_data/logs forward when it's false, so this workflow can always be
 * joined against every row regardless of whether that row has a ligand.
 */
process extract_ligand {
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
        tuple val(name), path("ligand_extracted/*")

    script:
        """
        mkdir -p ligand_extracted

        python3 ${py_script} --system_dir input --output_dir ligand_extracted --mdconfig ${md_config}
        """
}

process protonate_ligand {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_low'
    input:
        tuple val(name), path('input/*')
        path py_script
        path md_config
        path ligand_templates_dir

    output:
        tuple val(name), path("ligand_protonated/*")

    script:
        """
        mkdir -p ligand_protonated

        python3 ${py_script} --system_dir input --output_dir ligand_protonated --mdconfig ${md_config} --ligand_templates_dir ${ligand_templates_dir}
        """
}

process parameterize_ligand {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_low'
    input:
        tuple val(name), path('input/*')
        path py_script
        path cache_script
        path md_config
        path ligand_templates_dir
    output:
        tuple val(name), path("ligand_parameterized/*")

    script:
        """
        mkdir -p ligand_parameterized

        python3 ${py_script} --system_dir input --output_dir ligand_parameterized --mdconfig ${md_config} --ligand_templates_dir ${ligand_templates_dir}
        """
}

workflow LIGAND_PARAMETERIZATION {
    take:
        process_row_out  // tuple(name, path) - same shape as system_setup's process_row.out

    main:
        md_config = file("${projectDir}/conf/md.yaml")
        ligand_templates_dir = file("${moduleDir}/resources/ligand_templates")

        script = file("${projectDir}/python/scripts/ligand_parameterization/extract_ligand.py")
        extract_ligand(
            process_row_out,
            script,
            md_config,
        )

        script = file("${projectDir}/python/scripts/ligand_parameterization/protonate_ligand.py")
        protonate_ligand(
            extract_ligand.out,
            script,
            md_config,
            ligand_templates_dir,
        )

        script = file("${projectDir}/python/scripts/ligand_parameterization/parameterize_ligand.py")
        cache_script = file("${projectDir}/python/scripts/ligand_parameterization/ligand_param_cache.py")
        parameterize_ligand(
            protonate_ligand.out,
            script,
            cache_script,
            md_config,
            ligand_templates_dir,
        )

    emit:
        parameterize_ligand.out
}