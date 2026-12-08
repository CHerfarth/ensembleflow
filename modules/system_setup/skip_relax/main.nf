process skip_relax {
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
        tuple val(name), path("relaxed/*")

    script:
        """
        mkdir -p relaxed

        python3 ${moduleDir}/resources/skip_relax.py --system_dir input --output_dir relaxed --mdconfig ${md_config}
        """
}