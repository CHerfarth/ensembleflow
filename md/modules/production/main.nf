process production {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"
    
    label 'process_long'
    label 'process_gpu'

    input:
        path input_dirs 
        path py_script     // <--- NEW: Accept script as input

    output: 
        path "complexes/*" 

    script:
        """
        mkdir -p complexes
        python3 ${py_script} --input_dir . --output_dir complexes
        """
}

workflow RUN_PRODUCTION {
    take:
        equilibrated_complexes // Channel of directories 

    main:
        // Define the script location relative to the module file
        production_script = file("${moduleDir}/resources/production.py")

        // Pass the channel AND the script file to the process
        production(equilibrated_complexes, production_script)
    
    emit:
        production.out
}