process analysis {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_low'

    input:
        path input_dirs
        path py_script    // <--- NEW: Accept script as input
        path md_config

    output:
        path "complexes/*"

    script:
        """
        mkdir -p complexes
        # CHANGED: Run the staged script file directly
        python3 ${py_script} --input_dir . --output_dir complexes --mdconfig ${md_config}
        """
}

workflow ANALYSE {
    take:
        complexes_with_finished_mds // Channel of directories 

    main:
        // Define the script location
        analyze_script = file("${moduleDir}/resources/analyze_dcd.py")
        
        // Create a file object for the MD config
        md_config = file("${projectDir}/conf/md.yaml")

        // Pass the script and config as arguments
        analysis(complexes_with_finished_mds, analyze_script, md_config)

    emit:
        analysis.out
}