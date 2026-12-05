process analysis {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    tag "${name}"
    label 'process_low'

    input:
        tuple val(name), path(traj_dirs)
        path md_config

    output:
        tuple val(name), path("analysis/*")

    script:
        """
        mkdir -p analysis
        python3 ${moduleDir}/resources/analyze.py --traj_dirs ${traj_dirs} --output_dir analysis --mdconfig ${md_config}
        """
}