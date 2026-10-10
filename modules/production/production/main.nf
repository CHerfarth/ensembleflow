process production {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_long'
    label 'process_gpu'

    input:
        tuple val(meta), val(size), path('input/*')
        path md_config

    output:
        tuple val(meta), val(size), path("production/*")

    script:
        """
        mkdir -p production
        echo "Starting production" >> production/log.log
        python3 ${moduleDir}/resources/production.py --system_dir input --output_dir production --mdconfig ${md_config}
        """
}