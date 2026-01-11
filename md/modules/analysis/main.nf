process analysis {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"

    label 'process_low'

    input:
        path input_dirs
        path py_script    // <--- NEW: Accept script as input

    output:
        path "complexes/*"

    script:
        """
        mkdir -p complexes
        # CHANGED: Run the staged script file directly
        python3 ${py_script} --input_dir . --output_dir complexes
        """
}

workflow ANALYSE {
    take:
        complexes_with_finished_mds // Channel of directories 

    main:
        // Define the script location
        analyze_script = file("${moduleDir}/resources/analyze_dcd.py")

        // Pass the script as the second argument
        analysis(complexes_with_finished_mds, analyze_script)

    emit:
        analysis.out
}