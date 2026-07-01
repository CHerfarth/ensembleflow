process production {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"
    
    label 'process_long'
    label 'process_gpu'
    publishDir "${params.outdir}/systems", mode: 'copy', saveAs: { fn -> fn.replaceFirst(/^production_out\//, '') }
    input:
        tuple val(id), val(traj_index), path(system_dir)
        path py_script
        path md_config

    output: 
        tuple val(id), val(traj_index), path("production_out/*/*")

    script:
        """
        mkdir -p production_out
        python3 ${py_script} --system_dir ${system_dir} --output_dir production_out --mdconfig ${md_config}
        """
}

workflow RUN_PRODUCTION {
    take:
        equilibrated_systems // Channel of id, size, system dir

    main:
        // Define the script location relative to the module file
        production_script = file("${moduleDir}/resources/production.py")
        
        // Create a file object for the MD config
        md_config = file("${projectDir}/conf/md.yaml")

        // Pass the channel, script file, and config to the process
        production(equilibrated_systems, production_script, md_config)
    
    emit:
        production.out
}