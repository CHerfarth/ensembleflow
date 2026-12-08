process cap_termini {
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
        tuple val(name), path("capped/*")

    script:
        """
        mkdir -p capped

        python3 ${moduleDir}/resources/cap_termini.py --system_dir input --output_dir capped --mdconfig ${md_config}
        """
}