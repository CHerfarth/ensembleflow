process analysis {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_low'

    input:
        tuple val(id), val(size), path(system_dir)
        path py_script
        path md_config

    output:
        tuple val(id), val(size), path("analysis_out/")

    script:
        """
        mkdir -p analysis_out
        python3 ${py_script} --system_dir ${system_dir} --output_dir analysis_out --mdconfig ${md_config}
        """
}

workflow ANALYSE {
    take:
        systems_with_finished_mds // Channel of id, size, system dir

    main:
        // Define the script location
        analyze_script = file("${moduleDir}/resources/analyze_dcd.py")
        
        // Create a file object for the MD config
        md_config = file("${projectDir}/conf/md.yaml")

        // Pass the script and config as arguments
        analysis(systems_with_finished_mds, analyze_script, md_config)

    emit:
        analysis.out
}