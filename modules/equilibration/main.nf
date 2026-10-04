process equilibrate_systems {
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
        tuple val(meta), val(size), path("equilibration/*")
    script:
        """
        mkdir -p equilibration
        echo "Starting equilibration" >> equilibration/log.log
        python3 ${py_script} --system_dir input --output_dir equilibration --traj_index ${meta.traj_index} --mdconfig ${md_config}
        """
}

workflow EQUILIBRATE {
    take:
        minimized_systems // Channel of id, size, files

    main:
        // Define the script location
        equilibrate_script = file("${projectDir}/python/scripts/equilibration/equilibrate.py")
        
        // Create a file object for the MD config
        md_config = file("${projectDir}/conf/md.yaml")

        // Pass the script and config as arguments
        equilibrate_systems(minimized_systems, equilibrate_script, md_config)

    emit:
        equilibrate_systems.out
} 