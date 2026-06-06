process create_output_structure{
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container : null }"

    label 'process_low'

    input:
        tuple val(key), path(system_dirs, stageAs: "system_dir_*")
        path organize_script

    output:
        path("systems/*")

    script:
        """
        traj=1
        for dir in ${system_dirs}; do
            python3 ${organize_script} --system_dir \${dir} --output_dir systems --traj_number \${traj}
            let traj+=1
        done
        """
}


workflow COLLECT_AND_EMIT{
    take:
        finished_systems

    main:
        organize_script = file("${moduleDir}/resources/organize.py")

        grouped_systems = finished_systems.groupBy()

        create_output_structure(grouped_systems, organize_script)

    emit:
        create_output_structure.out
}
