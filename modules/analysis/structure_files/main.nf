process structure_files {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    tag "${name}"
    label 'process_low'

    input:
        tuple val(name), val(id), path('input/*')

    output:
        tuple val(name), path(id)

    script:
        """
        mkdir -p ${id}
        cp -r input/* ${id}/
        """
}