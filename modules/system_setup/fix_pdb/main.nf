process fix_pdb {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    tag "${name}"
    label 'process_low'
    input:
        tuple val(name), path('input/*')
        path md_config

    output:
        tuple val(name), path("fixed/*")

    script:
        """
        mkdir -p fixed

        python3 ${moduleDir}/resources/fix_pdb.py --system_dir input --output_dir fixed --mdconfig ${md_config}
        """
}