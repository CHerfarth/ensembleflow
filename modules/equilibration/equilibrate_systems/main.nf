process equilibrate_systems {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    tag "${meta.id}"
    label 'process_long'
    label 'process_gpu'

    input:
        tuple val(meta), val(size), path('input/*')
        path md_config

    output:
        tuple val(meta), val(size), path("equilibration/*")

    script:
        """
        mkdir -p equilibration
        echo "Starting equilibration" >> equilibration/log.log
        python3 ${moduleDir}/resources/equilibrate.py --system_dir input --output_dir equilibration --traj_index ${meta.traj_index} --mdconfig ${md_config}
        """
}