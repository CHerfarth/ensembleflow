process structure_files {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_low'

    input:
        tuple val(index), path('input/*')
        path py_script
        path md_config

    output:
        path("traj_${index}")

    script:
        """
        mkdir -p traj_${index}
        cp -r input/* traj_${index}/
        """
}
process analysis {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_low'

    input:
        tuple path(traj_dirs)
        path py_script
        path md_config

    output:
        path("analysis/*")

    script:
        """
        mkdir -p analysis
        python3 ${py_script} --base_dir . --traj_dirs ${traj_dirs} --mdconfig ${md_config}
        """
}

workflow ANALYSE {
    take:
        produced // Channel of meta, size, system dir

    main:
        analyze_script = file("${moduleDir}/resources/analyze.py")
        md_config = file("${projectDir}/conf/md.yaml")

        grouped = produced.map { meta, size, files -> 
            def traj = [index: meta.traj_index, files: files]
            tuple( meta.name, size, traj )}
            .groupBy()
        
        structured = structure_files(grouped).collect()

        analysis(structured, analyze_script, md_config)

    emit:
        analysis.out
}