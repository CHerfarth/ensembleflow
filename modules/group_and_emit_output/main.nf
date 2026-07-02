process create_output_structure{
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container : null }"
    label 'process_low'
    publishDir "${params.outdir}", mode: params.publish_dir_mode

    input:
        path system_dir
        path organize_script

    output:
        path("systems/*/*")

    script:
    """
    python3 ${organize_script} --system_dir ${system_dir} --output_dir systems
    """

}

workflow COLLECT_AND_EMIT{
    take:
        finished_systems

    main:
        organize_script = file("${moduleDir}/resources/organize.py")

        // Drop id and size, emit each traj dir individually
        individual_dirs = finished_systems
            .map { id, size, dir -> dir }

        create_output_structure(individual_dirs, organize_script)

    emit:
        create_output_structure.out
}