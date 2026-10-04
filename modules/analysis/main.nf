process structure_files {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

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

process analysis {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_low'

    input:
        tuple val(name), path(traj_dirs)
        path py_script
        path md_config

    output:
        tuple val(name), path("analysis/*")

    script:
        """
        mkdir -p analysis
        python3 ${py_script} --traj_dirs ${traj_dirs} --output_dir analysis --mdconfig ${md_config}
        """
}

workflow ANALYSE {
    take:
        produced // Channel of [meta, size, production files] per trajectory

    main:
        analyze_script = file("${projectDir}/python/scripts/analysis/analyze.py")
        md_config = file("${projectDir}/conf/md.yaml")

        structured = structure_files(
            produced.map { meta, size, files -> tuple(meta.name, meta.id, files) }
        )
        per_system = structured.groupBy()
        analysis(per_system, analyze_script, md_config)

    emit:
        analysis.out
}
