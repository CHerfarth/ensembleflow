process production {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"
    
    label 'process_long'
    label 'process_gpu'
    input:
        tuple val(meta), val(size), path('input/*')
        path py_script
        path md_config

    output: 
        tuple val(meta), val(size), path("production/*")

    script:
        """
        mkdir -p production
        echo "Starting production" >> production/log.log
        python3 ${py_script} --system_dir input --output_dir production --mdconfig ${md_config}
        """
}

workflow RUN_PRODUCTION {
    take:
        equilibrated_systems // Channel  of meta, size, system files 

    main:
        // Define the script location relative to the module file
        production_script = file("${projectDir}/python/scripts/production/production.py")
        
        // Create a file object for the MD config
        md_config = file("${projectDir}/conf/md.yaml")

        // Pass the channel, script file, and config to the process
        production(equilibrated_systems, production_script, md_config)
    
    emit:
        production.out
}