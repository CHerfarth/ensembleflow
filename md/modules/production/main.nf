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
        path md_config

    output: 
        path "complexes/*" 

    script:
        """
        mkdir -p complexes
        python3 ${py_script} --input_dir . --output_dir complexes --mdconfig ${md_config}
        """
}

workflow RUN_PRODUCTION {
    take:
        equilibrated_complexes // Channel of directories 

    main:
        // Define the script location relative to the module file
        production_script = file("${moduleDir}/resources/production.py")
        
        // Create a file object for the MD config
        md_config = file("${projectDir}/conf/md.yaml")

        // Pass the channel, script file, and config to the process
        production(equilibrated_complexes, production_script, md_config)
    
    emit:
        production.out
}