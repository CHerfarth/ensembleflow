process equilibrate_systems {
    conda params.conda_env
    container "${ workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer' ? params.singularity_container :
                 workflow.containerEngine == 'docker' ? params.docker_container :
                 null }"
    
    label 'process_long'
    label 'process_gpu'
    
    input:
        //tuple val(id), val(size), path(system_dir) 
       // tuple val(id), val(size), path(system_dir), val(traj_name)
        tuple val(id), val(size), path(system_dir), val(traj_name), val(traj_index)
        path py_script
        path md_config

    output: 
        //tuple val(id), val(size), path("equilibration_out/") 
        tuple val(id), val(size), path("${traj_name}/")

    script:
        """
        mkdir -p ${traj_name}
        python3 ${py_script} --system_dir ${system_dir} --output_dir ${traj_name} --traj_index ${traj_index} --mdconfig ${md_config}
        """
        //mkdir -p equilibration_out 
        //python3 ${py_script} --system_dir ${system_dir} --output_dir equilibration_out --mdconfig ${md_config}
}

workflow EQUILIBRATE {
    take:
        minimized_systems // Channel of id, size, system dir
    

    main:
        // Define the script location
        equilibrate_script = file("${moduleDir}/resources/equilibrate.py")
        
        // Create a file object for the MD config
        md_config = file("${projectDir}/conf/md.yaml")

        // Pass the script and config as arguments
        equilibrate_systems(minimized_systems, equilibrate_script, md_config)

    emit:
        equilibrate_systems.out
} 